"""Export each panel with the exact script offered on the site, inside a fresh working copy."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile

from import_cns_templates import SITE, zip_support, SECRET
from panel_specs import panels, KEYS, NOTES
from split_panels import script

def sha(b):
    return hashlib.sha256(b).hexdigest()

def size(p):
    with p.open("rb") as f:
        header=f.read(24)
    assert header[:8]==b"\x89PNG\r\n\x1a\n"
    return list(struct.unpack(">II",header[16:24]))

def copy_input(src, stage, relative):
    file=(src/relative).resolve(strict=True)
    if not file.is_relative_to(src):
        raise ValueError(relative)
    dest=stage/relative
    dest.parent.mkdir(exist_ok=True,parents=True)
    if file.is_dir():
        shutil.copytree(file,dest)
    else:
        shutil.copyfile(file,dest)


def render(job):
    i, source, spec, files = job
    key, k=KEYS[i],spec["id"]
    tag=f"{i}.{k}"
    target=SITE/key/"panels"
    text=script(i,spec)
    name="export_"+k+".py"
    if SECRET.search(text):
        raise ValueError(tag+" credential check")
    with TemporaryDirectory(prefix="panel_") as folder:
        stage=Path(folder)
        for n,b in files:
            (stage/n).write_bytes(b)
        for rel in spec["inputs"]:
            copy_input(source/key,stage,rel)
        (stage/name).write_bytes(text.encode())
        env=dict(os.environ,PYTHONUTF8="1",PYTHONDONTWRITEBYTECODE="1",
                 SOURCE_DATE_EPOCH="1735689600",MPLBACKEND="Agg",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        command=(f"import export_{k} as p; p.export({310 if i in (4,7,8) and k in "DEFHIG" else 155}, ('png',)); "
                 f"p.Path('panels/panel_{k}.png').rename('thumb.png'); p.export()")
        r=subprocess.run([sys.executable,"-c",command],env=env,cwd=stage,
                         timeout=180,text=True,capture_output=True,encoding="utf-8")
        if r.returncode or "Glyph " in r.stderr:
            print(tag,"FAILED",r.stderr[-1800:],flush=True)
            return False
        if r.stderr:
            print(tag, r.stderr[:350],flush=True)
        target.mkdir(exist_ok=True,parents=True)
        base=stage/"panels"/("panel_"+k)
        media={name:stage/name,k+".png":base.with_suffix(".png"),k+".pdf":base.with_suffix(".pdf"),
               k+".thumb.png":stage/"thumb.png"}
        spec["px"]=size(media[k+".png"])
        for n,f in media.items():
            assert f.stat().st_size>500
            shutil.copyfile(f,target/n)
        print(tag,spec["px"],flush=True)
        return True


def prepare(i, source, p):
    key=KEYS[i]
    assert p["key"]==key
    files=[]
    for f in p["files"]:
        n=f["name"]
        b=(SITE/"files"/key/n).read_bytes()
        assert sha(b)==f["sha256"]==sha((source/key/n).read_bytes()),n
        files.append((n,b))
    return [(i,source,s,files) for s in panels(i)]


def bundle(i,jobs):
    key=KEYS[i]
    folder=SITE/key/"panels"
    pack=jobs[0][-1].copy()
    pack.append(("requirements-panels.txt",b"matplotlib>=3.9\nnumpy>=1.26\npandas>=2.1\nscipy>=1.11\nPillow>=10\nopenpyxl>=3.1\n"))
    records=[]
    note=["# 分图导出", "",NOTES[i],"所有预览仅供版式参考。请在解压出的工作副本中运行，脚本可能更新演示表。",
          "安装 Python 3.12 和 Arial 字体。进入本目录，运行 python -m pip install -r requirements-panels.txt。",
          "原始输入文件不在下载包中。下表按脚本列出需补充的相对路径。完成后会在 panels/ 导出 PNG 与 PDF。",
          "","| 命令 | 图名 | 需要补充 |","| --- | --- | --- |"]
    for _,_,s,_ in jobs:
        k=s["id"]
        name="export_"+k+".py"
        expected=script(i,s).encode()
        if expected!=(folder/name).read_bytes():
            raise ValueError("Re-render "+key+" "+k)
        pack.append((name,expected))
        s["px"]=size(folder/(k+".png"))
        s["sha256"]={n:sha((folder/n).read_bytes()) for n in [name,k+".png",k+".thumb.png",k+".pdf"]}
        records.append(s)
        note.append(f"| python {name} | {s['title']} | {', '.join(s['inputs']) or '包内示例'} |")
    pack.append(("分图说明.md",("\n".join(note)+"\n").encode()))
    zip_support(SITE/"downloads"/f"{key}-panels.zip",key,pack)
    (folder/"index.json").write_text(json.dumps({"note":NOTES[i],"items":records},ensure_ascii=False,indent=2)+"\n",
                                    encoding="utf-8",newline="\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--only",nargs="+",help="Project index or project.panel, for example 1.a 2")
    args=parser.parse_args()
    projects={p["key"]:p for p in json.loads((SITE/"catalog.json").read_text(encoding="utf-8"))["projects"]}
    chosen=set(args.only or map(str,range(len(KEYS))))
    groups={i:prepare(i,args.source.resolve(strict=True),projects[key]) for i,key in enumerate(KEYS)
            if any(x.split(".")[0]==str(i) for x in chosen)}
    todo=[j for i,js in groups.items() for j in js if str(i) in chosen or f"{i}.{j[2]['id']}" in chosen]
    if not todo:
        raise ValueError("No panels selected")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results=list(pool.map(render,todo))
    print("Rendered",sum(results),"/",len(todo))
    if not all(results):
        sys.exit(1)
    for i,jobs in groups.items():
        bundle(i,jobs)
