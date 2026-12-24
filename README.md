# SciDraw 科研绘图复刻档案

[浏览归档站](https://haao-sys.github.io/scidraw-reproduction-archive/) · [完整上游归档副本](https://github.com/Haao-sys/scidraw-gallery) · [SciDraw 原站](https://scidraw.msttnote.cn/)

按 SciDraw 原站顺序收录 172 个科研绘图案例。每个案例包含模拟数据样图、PNG 和 PDF、数据字段、可调用的 Python 入口以及原图链接。156 个案例关联公开教程代码，归档站可查看固定版本的整篇脚本及代码段。共享教程里缺少专属变体的案例会在页面注明。

目前 001–004、007、052–054 共 8 张已对照原图校准版式，另有 16 张专用模拟重绘。其余 148 张是通用图型示例。本站样图由独立的 Python 例程使用模拟数据生成。上游教程代码可在案例页查看，部分教程的原始 CSV 或 Excel 表未随归档提供。

## 本地运行

```powershell
git clone https://github.com/Haao-sys/scidraw-reproduction-archive.git
cd scidraw-reproduction-archive
python -m pip install -r requirements.txt
python 复现.py 007
python 复现.py 058 --show
python 复现.py 058 --export-inputs 示例输入/058
python 复现.py 058 --input 示例输入/058/main.tsv --extra terms=示例输入/058/terms.tsv --out 输出/058_替换输入
```

示例输入为模拟数据。请将主表和所需附表替换为自己的 CSV 或 TSV。PNG 和 PDF 默认写入「输出」。

## 维护网站

修改 `docs/catalog.json` 后运行 `python build_site.py` 生成目录和案例页面。案例运行参数保存在 `案例/编号/规格.json`。在根目录运行 `python 共用代码/生成样图.py --only 7` 可以更新 007 样图。GitHub Pages 从 `main` 分支的 `docs/` 发布。

## 来源

原始图表与教程来自 MsTt 笔记及 SciDraw，版权归原作者。上游 [Avi7ii/scidraw-gallery](https://github.com/Avi7ii/scidraw-gallery) 的项目软件采用 MIT 许可证，归档副本保留其历史、署名和许可证。本站教程链接固定到归档提交 `e54a5386c6ad58ac071016571c5b2b060d5b4ef2`。原站图可通过逐图链接查看。
