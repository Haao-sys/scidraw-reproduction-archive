"""Build an editable, offline working copy outside the public website."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from urllib.parse import quote

from import_cns_templates import SITE
from render_panels import copy_input

def write(path,text):
    path.write_text(text,encoding="utf-8",newline="\n")


def link(path,to):
    rel=quote(os.path.relpath(to,path.parent).replace("\\","/"),safe="/")
    write(path,f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta http-equiv="refresh" content="0;url={rel}"><title>CNS 分图模板</title><a href="{rel}">查看图片与代码</a></html>\n')


def local_code(code):
    """Keep drawing functions identical. Only imports and output paths change."""
    bootstrap="""# 本地目录将共用脚本和输入集中在同一套图的「模板文件」下。
import sys
TEMPLATE_DIR = Path(__file__).resolve().parent.parent / "模板文件"
sys.path.insert(0, str(TEMPLATE_DIR))
sys.dont_write_bytecode = True
"""
    return (code.replace('import matplotlib\n',bootstrap+'import matplotlib\n',1)
            .replace('和原项目的 .py 及配置放在同一目录，在工作副本中执行','在本分图目录中执行')
            .replace('(folder / "source_data")','(TEMPLATE_DIR / "source_data")')
            .replace('out = folder / "panels"', 'out = folder / "新导出"'))


def prepare(source,dest):
    catalog=json.loads((SITE/"catalog.json").read_text(encoding="utf-8"))
    dest.mkdir(parents=True,exist_ok=False)
    jobs=[]
    for ix,p in enumerate(catalog["projects"],1):
        key=p["key"]
        media=SITE/key/"panels"
        items=json.loads((media/"index.json").read_text(encoding="utf-8"))["items"]
        folder=dest/f"{ix:02d} {p['title']}"
        common=folder/"模板文件"
        common.mkdir(parents=True)
        for f in p["files"]:
            raw=(SITE/"files"/key/f["name"]).read_bytes()
            if hashlib.sha256(raw).hexdigest()!=f["sha256"]:
                raise ValueError(f["name"])
            (common/f["name"]).write_bytes(raw)
        for name in sorted({r for s in items for r in s["inputs"]}):
            copy_input(source/key,common,name)
        link(folder/"分图目录.html",SITE/key/"index.html")
        for s in items:
            k=s["id"]
            sub=folder/f"{k} {s['title']}"
            sub.mkdir()
            script=sub/f"export_{k}.py"
            code=local_code((media/script.name).read_text(encoding="utf-8"))
            write(script,code)
            for ext in (".png",".pdf"):
                shutil.copyfile(media/(k+ext),sub/(k+ext))
            link(sub/"查看图片与代码.html",SITE/key/f"panel-{k}.html")
            jobs.append((script,k,s["sha256"][k+".png"]))
    link(dest/"分图导航.html",SITE/"index.html")
    shutil.copyfile(SITE/"panels.tsv",dest/"分图索引.tsv")
    write(dest/"使用说明.md","""# CNS 分图模板

打开 [分图导航](分图导航.html) 查找图片、查看源函数和下载代码。网页上的 ZIP 仅收录代码和配置，本地工作副本已经带上必需的示例输入。

每套按原图字母分目录。四区热图的 B1 至 B4 从左到右排列。每个分图目录里有 PNG、PDF、绘图脚本与网页入口。使用 Python 3.12 和 Arial 字体，依赖包括 Matplotlib、NumPy、pandas、SciPy、Pillow、openpyxl。

在分图目录用 Python 运行 export_字母.py，输出放在该分图的「新导出」目录。再次运行会更新这里的同名文件。初始 PNG 和 PDF 会保留。模板文件里的脚本、配置和输入由同一套分图共用。修改数据前建议复制整套目录，部分脚本会更新演示数据。

图像来自既有版式复现项目。图中的模拟数值、参考图估值、示例条带、显微图和统计标记仅供版式参考。
""")
    return jobs


def check(job):
    """Validate the portable layout in a separate fresh copy, including the PNG bytes."""
    script,k,expected=job
    with TemporaryDirectory(prefix="local_panel_") as temp:
        parent=Path(temp)
        sub=parent/script.parent.name
        sub.mkdir()
        shutil.copy2(script,sub/script.name)
        shutil.copytree(script.parent.parent/"模板文件",parent/"模板文件")
        env=dict(os.environ,PYTHONUTF8="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MPLBACKEND="Agg")
        r=subprocess.run([sys.executable,script.name],cwd=sub,capture_output=True,encoding="utf-8",env=env,timeout=180)
        if r.returncode or "Glyph " in r.stderr:
            raise RuntimeError(f"{sub.name} {r.stderr[-800:]}")
        png=sub/"新导出"/f"panel_{k}.png"
        if hashlib.sha256(png.read_bytes()).hexdigest()!=expected:
            raise ValueError(f"Different PNG: {sub.name}")
        assert png.with_suffix(".pdf").stat().st_size>500
        print("OK",sub.name,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    dest=args.destination.resolve()
    if dest.is_relative_to(SITE.parent.parent):
        raise ValueError("Keep offline templates and private inputs outside the repository")
    jobs=prepare(args.source.resolve(strict=True),dest)
    if args.verify:
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(check,jobs))
    print(len(jobs),"panel folders ready")
