# 科研绘图代码档案

[在线归档站](https://haao-sys.github.io/scidraw-reproduction-archive/) · [CNS 复现模板](https://haao-sys.github.io/scidraw-reproduction-archive/cns/) · [SciDraw 原站](https://scidraw.msttnote.cn/)

## SciDraw 原图与作者教程

按原站编号组织 172 张 SciDraw 原图。156 个案例关联公开教程代码，包含对应本图的代码段和同篇教程共享代码。站内提供浏览、复制和原文件下载，暂无归档源码的案例保留原图与现有教程链接。

作者教程代码来自 [完整归档副本](https://github.com/Haao-sys/scidraw-gallery)，固定在提交 e54a5386c6ad58ac071016571c5b2b060d5b4ef2。可通过站点访问 530 个分段和 91 个整篇代码文件。原图来自 [SciDraw](https://scidraw.msttnote.cn/)，教程来自 MsTt 笔记，原始图表和教程版权归原作者。上游 [Avi7ii/scidraw-gallery](https://github.com/Avi7ii/scidraw-gallery) 的归档软件采用 MIT 许可证。

## CNS 复现模板

收录 11 套模板的 53 个原脚本。沿用原图字母，按绘图逻辑拆出 [88 个分图](https://haao-sys.github.io/scidraw-reproduction-archive/cns/)，涵盖 22 种图型。可搜索图名、函数、输入和英文关键词，按图型、项目与运行条件筛选。收藏保存在当前浏览器中。

每个分图页面提供 PNG、PDF、实际导出的 Python 分图脚本、原函数及整套源码。若多图共用同一个函数，分图脚本只调用对应分支。四区聚类热图 B 按从左到右编号 B1 至 B4，各自保留色标。H3K36me3 的分图单独调整了标题、标签、图例或色标位置。完整源文件仍按原字节保存。

下载整套分图 ZIP 并解压，使用 Python 3.12，在包内运行 `python -m pip install -r requirements-panels.txt`。例如脑细胞模板的 [B 图](https://haao-sys.github.io/scidraw-reproduction-archive/cns/brain_cell_figure_aesthetic/panel-B.html) 对应 `python export_B.py`。在副本中运行，部分原函数会更新演示表。

45 个分图可使用包内示例。其余 43 个按页面清单补充输入。查看 [分图索引](docs/cns/panels.tsv)。公开包不含原始数据、参考图或工作簿。模板使用模拟值、图像估值或参考素材，个别显微图和条带保留参考图内容。图示及统计标记仅供版式参考。

## 维护

运行 `python build_site.py` 根据已归档的文件和清单生成页面，同时核对分图脚本与图片哈希。GitHub Pages 从 main 分支的 docs/ 发布。

如需更新模板，先核对 `panel_specs.py` 的输入清单与 `split_panels.py` 的源函数和行范围。使用受信任的本地模板，按顺序执行以下命令。渲染过程在临时目录中分图运行，原始文件单独保管。

```powershell
python import_cns_templates.py "<原模板目录>"
python render_panels.py "<原模板目录>"
python build_site.py
python make_local.py "<原模板目录>" "<站点仓库以外的新目录>" --verify
```

最后一步按分图生成本地工作副本、配置相对导入路径、复制所需示例输入，重新运行每个脚本并核对 PNG。此目录仅用于本地复用。
