"""Copy the user's CNS template code and build portable code bundles for the archive."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import re
import zipfile

ROOT = Path(__file__).resolve().parent
SITE = ROOT / "docs" / "cns"
PACKAGES = {
    "adipose_figure_aesthetic": ("脂肪组织多面板图", "队列矩阵、细胞亚群网络、分组比例和雷达图。", "Fig1.py"),
    "atf4_figure_aesthetic": ("ATF4 多面板图", "小提琴图、表达矩阵、富集气泡、基因网络和火山图。", "Fig1.py"),
    "brain_cell_figure_aesthetic": ("脑细胞单细胞图", "嵌入散点、marker 气泡、空间散点和细胞组成。", "Fig1.py"),
    "clustered_heatmap_aesthetic": ("四区聚类热图", "分块聚类热图、树状轨道和矢量导出。", "Fig1.py"),
    "cns_figure_aesthetic": ("CNS 单细胞综合图", "组成、嵌入、箱线图和指标面板的固定画布。", "Fig_reproduce.py"),
    "fabp7_organoid_figure": ("FABP7 类脑器官图", "A–L 面板与 Excel 驱动的数据输入。", "Fig1.py"),
    "h3k36me3_figure_aesthetic": ("H3K36me3 多面板图", "热图、实验流程示意和成图脚本。", "Fig1.py"),
    "myt1l_figure_aesthetic": ("MYT1L 胚胎脑单核图", "A–J 拼版、质控、嵌入散点和组别对照。", "Fig1.py"),
    "myt1l_neuron_figure_aesthetic": ("MYT1L 神经元图", "A–G 拼版、嵌入、GO 气泡、箱线和伪时间。", "Fig1.py"),
    "singlecell_style": ("单细胞画图样式模板", "模拟分组、嵌入散点、marker 与真实 H5AD 输入入口。", "Fig1.py"),
    "zbtb10_figure_aesthetic": ("ZBTB10 多面板图", "A–J 布局、富集条形、热图和启动子示意。", "Fig1.py"),
}
CODE_TYPES = {".py", ".r", ".rmd", ".jl", ".m", ".sh", ".cmd", ".ps1"}
SUPPORT = {
    "README.md", "使用说明.md", "FIGURE_CONTRACT.md",
    "requirements.txt", "settings.json", "requirements-h5ad.txt", "style.json", "figure_manifest.json", "environment.yml", "pyproject.toml",
}
CENTRAL_NOTE = "figure_aesthetic_style_notes.md"
SECRET = re.compile(
    r"-----BEGIN (?:[A-Z0-9]+ )*PRIVATE KEY-----|"
    r"\b(?:gh[pousr]_[A-Za-z0-9]{25,}|AKIA[A-Z0-9]{16}|sk-[A-Za-z0-9]{25,})\b|"
    r"""(?im:\b(?:api[_-]?key|access[_-]?token|client[_-]?secret|password)\s*[:=]\s*["'][^"'\n]{8,}["'])"""
)


def original_bytes(path, source):
    if path.is_symlink() or not path.resolve().is_relative_to(source):
        raise ValueError(f"File escapes the CNS source directory: {path.name}")
    payload = path.read_bytes()
    try:
        text=payload.decode("utf-8-sig")
        encoding="utf-8"
    except UnicodeDecodeError:
        text=payload.decode("gb18030")
        encoding="gb18030"
    if SECRET.search(text):
        raise ValueError(f"Review a possible credential before adding {path.name}.")
    if path.suffix.lower() == ".py":
        ast.parse(text, filename=path.name)
    return payload, encoding


def file_entry(path, source, destination):
    payload, encoding=original_bytes(path,source)
    destination.parent.mkdir(parents=True,exist_ok=True)
    destination.write_bytes(payload)
    return {"name":path.name,"bytes":len(payload),"sha256":hashlib.sha256(payload).hexdigest(),"encoding":encoding}, payload


def zip_support(path,folder,files):
    path.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(path,"w",compression=zipfile.ZIP_DEFLATED) as bundle:
        for name,payload in files:
            info=zipfile.ZipInfo(f"{folder}/{name}",date_time=(2025,1,1,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED
            info.external_attr=0o644<<16
            bundle.writestr(info,payload)


def import_templates(source):
    source=source.resolve(strict=True)
    projects=[]
    for folder, (title,description,entry) in PACKAGES.items():
        path=source/folder
        if not path.is_dir() or path.resolve().parent!=source:
            raise ValueError(f"Missing CNS template pack: {folder}")
        selected=sorted((x for x in path.iterdir() if x.is_file() and
                         (x.suffix.lower() in CODE_TYPES or x.name in SUPPORT)),
                        key=lambda x:(x.name!=entry,x.suffix.lower() not in CODE_TYPES,x.name.lower()))
        if not selected or selected[0].name!=entry:
            raise ValueError(f"Entry point {entry} is missing in {folder}")
        metadata=[]
        content=[]
        for file in selected:
            info,payload=file_entry(file,source,SITE/"files"/folder/file.name)
            metadata.append(info)
            content.append((file.name,payload))
        note=(
            "此包收录模板源码和配套配置。需要的源数据、参考图或 Excel 输入表请按各项目说明在本地提供。\n"
        ).encode("utf-8")
        archive=f"downloads/{folder}-code.zip"
        zip_support(SITE/archive,folder,[*content,("归档说明.txt",note)])
        projects.append({"key":folder,"title":title,"description":description,"entry":entry,"archive":archive,
                         "code_count":sum(x.suffix.lower() in CODE_TYPES for x in selected),"files":metadata})
    note,file_data=file_entry(source/CENTRAL_NOTE,source,SITE/"files"/CENTRAL_NOTE)
    catalog={"projects":projects,"style_notes":note}
    (SITE/"catalog.json").write_text(json.dumps(catalog,ensure_ascii=False,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(f"{len(projects)} packs, {sum(p['code_count'] for p in projects)} code files, "
          f"{sum(len(p['files']) for p in projects)+1} files in total")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    import_templates(parser.parse_args().source)
