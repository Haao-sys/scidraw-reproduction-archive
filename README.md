# 科研绘图代码档案

[在线归档站](https://haao-sys.github.io/scidraw-reproduction-archive/) · [CNS 复现模板](https://haao-sys.github.io/scidraw-reproduction-archive/cns/) · [SciDraw 原站](https://scidraw.msttnote.cn/)

## SciDraw 原图与作者教程

按原站编号组织 172 张 SciDraw 原图。156 个案例关联公开教程代码，包含对应本图的代码段和同篇教程共享代码。站内提供浏览、复制和原文件下载，暂无归档源码的案例保留原图与现有教程链接。

作者教程代码来自 [完整归档副本](https://github.com/Haao-sys/scidraw-gallery)，固定在提交 e54a5386c6ad58ac071016571c5b2b060d5b4ef2。可通过站点访问 530 个分段和 91 个整篇代码文件。原图来自 [SciDraw](https://scidraw.msttnote.cn/)，教程来自 MsTt 笔记，原始图表和教程版权归原作者。上游 [Avi7ii/scidraw-gallery](https://github.com/Avi7ii/scidraw-gallery) 的归档软件采用 MIT 许可证。

## CNS 复现模板

收录 11 套已保存的模板，包含 53 个脚本及样式、依赖和说明文件。每套模板提供代码 ZIP。项目需要的参考图、数据表和其他源数据按各自说明在本地提供。

## 维护

运行 python build_site.py 生成 SciDraw 和 CNS 栏目的页面。SciDraw 条目来自 docs/catalog.json。CNS 文件及清单来自 docs/cns/，在 Windows 端可用 python import_cns_templates.py <模板目录> 重新导入。GitHub Pages 从 main 分支的 docs/ 发布。
