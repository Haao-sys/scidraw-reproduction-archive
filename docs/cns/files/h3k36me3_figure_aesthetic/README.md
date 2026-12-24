# H3K36me3 Figure aesthetic template

这是一份按附件 Figure 的视觉语言制作的可复用模板。`Fig1.py` 使用确定性的示例数据，只用于检查版式、字号、颜色、轨道密度和导出效果，不代表真实实验结果。

运行：

```powershell
python Fig1.py
```

输出包括 `Fig1.pdf`、`Fig1.svg`、`Fig1.png`、`Fig1.tiff` 和 `Fig1_preview.png`。PDF/SVG 保留矢量文字和曲线，PNG/TIFF 用于预览或栅格化投稿。

替换真实数据时，保留以下结构即可：

- `profile_curves()`：a/c/e/f/i/j 的 TSS–TES profile 曲线。
- `heat_data()`：b/d 的 heatmap 矩阵；真实数据可直接替换为经过排序的矩阵。
- `draw_tracks()`：g/k 的 genome-browser 信号轨道、背景高亮和基因模型。
- `workflow()`：h 的实验流程图；如实验步骤改变，只修改图标和文字，不改变全图字体/配色规则。

核心风格参数记录在 `style.json`，包括画布比例、颜色语义、线宽、字号和轨道背景色。用户提供真实数据后，建议先固定每个 panel 的 y 轴范围、组别顺序和颜色语义，再替换示例数组。
