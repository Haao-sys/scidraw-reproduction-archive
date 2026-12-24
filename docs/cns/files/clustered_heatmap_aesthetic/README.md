# 四块聚类热图：美学复现

使用 Python / Matplotlib 重建参考图的版式和配色。每个色格、基因名称、列名称、标题、细线网格与树状线条均作为矢量图元导出。

**数据身份：图片估值，仅供美学复现。** 504 个色格从参考图片近似反推，保留原展示行序；四棵树描摹图中形态，不代表重新聚类。它们不能作为原始实验结果或统计分析输入。预览右下角也保留近似重建标识。

## 查看与运行

- `Fig1_preview.png`：轻量预览。
- `Fig1.pdf` / `Fig1.svg`：矢量成图，文字保持文字对象；SVG 适合在矢量编辑器中继续修改。
- `Fig1.png` / `Fig1.tiff`：600 dpi，183 × 79.3 mm。
- `Fig1.py`：主绘图源码，无参数 `main()`，导入不执行主流程。
- `style.json`：字体、线宽、尺寸、矩阵位置、色标范围及数据入口。
- `source_data/image_estimates.csv`：72 个基因行、7 类细胞，504 个图片估值。
- `source_data/palette.json`：从色标取得的蓝紫—白—珊瑚红连续颜色锚点。
- `source_data/dendrogram_traces.json`：参考树的矢量线段。
- `qa_report.json`：导出检查；`tavottofile/handoff.json`：实际 Tavotto 交接结果。

在此文件夹打开终端并运行：

```powershell
python .\Fig1.py
python .\qa_figure.py
```

主图依赖 `numpy`、`matplotlib`；只有选择真实聚类模式时才需要 `scipy`。QA 使用 `Pillow` 和 `PyMuPDF` 检查栅格尺寸、PDF 文字与矢量结构。无需联网或读取原附件即可重画。

## 可复用的美学

画布比例为 1440:624，宽 183 mm。左右两组各两个窄矩阵，顶部两条规则线连接比较标题。每个矩阵包含 18×7 格，矩阵与左侧树高度一致；基因在右侧逐行直标，细胞名称在下方旋转 90°。常规无衬线标题搭配斜体基因名称，避免粗体堆叠。

色值统一使用 −3 至 +3，以白色作为零点；大部分格子保持很浅的紫灰或粉红，仅少数强信号使用饱和蓝红。共用窄色标置于最右侧。网格 0.30 pt、框线 0.52 pt、树线 0.50 pt。字体与全部布局参数集中在 `style.json`。

## 换成真实数据

复制 CSV 为另一个文件，并在 `style.json` 中修改 `data_file`。CSV 字段为：

```text
panel,row_id,gene,Exc,Inh,Astro,Oligo,OPC,Mic,Vasc
```

`panel` 固定为四个面板标识 `down_inter_low`、`down_high_inter`、`up_inter_low`、`up_high_inter`。`row_id` 使用整数或以序号结尾的字符串，例如 `down_inter_low_01`；各面板内唯一。基因名称可以重复，数值须完整且有限。

真实数据建议同时设置 `row_mode` 为 `cluster`，源脚本将分别以 **Euclidean distance + average linkage** 计算各面板真实行聚类并同步调整基因行序。该默认方法需按研究目的评估；色标固定范围会截断超过 ±3 的显示颜色。默认 `reference` 模式仅适用于当前 18 行的美学重建，不应保留为真实数据的聚类结果。

真实数据全部替换且来源核实后，可将 `show_approximation_note` 设为 `false`，并更新数据身份、聚类方法及图注。当前模板不包含统计检验或显著性信息。

## Tavotto

出图后通过官方 CLI 将脚本和 PDF 交接。静态连接成功表示可尝试 Matplotlib 图内编辑；具体识别到哪些文字、色格和线条，以桌面元素树为准。查看 `tavottofile/handoff.json` 区分已登记、已请求打开和界面已验证的状态。
