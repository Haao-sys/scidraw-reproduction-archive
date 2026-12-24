# Figure aesthetic reproduction

这份示例用模拟数据复现参考图的视觉语言，重点是版式和绘图语法，数值不代表真实实验结果。

## 设计令牌

- 画布：白底，竖向单页拼版，13 个面板（a–m）。
- 字体：Arial 优先，DejaVu Sans/Liberation Sans 回退；正文约 7–8 pt。
- 轴线：仅保留左、下轴脊；深灰细线，短刻度，无厚重网格。
- 双组主色：珊瑚色 `#F06F6F` 与青绿色 `#12B7BA`。
- 表达色：蓝 → 青 → 黄 → 红；气泡颜色为浅粉 → 深红。
- 面板结构：UMAP（a–b）、表达峰形矩阵（c）、六个 split violin（d–i）、GO 富集气泡图（j）、基因网络（k）、火山图（l）、气泡矩阵（m）。

## 替换真实数据的位置

在脚本中替换以下函数即可保留整个视觉模板：

- `draw_umap`：替换为真实 UMAP 坐标和 cluster 标签。
- `draw_expression_panel`：替换表达矩阵。
- `make_violin_df`：替换为长表数据（`group / condition / value`）。
- `draw_enrichment`：替换 GO term、gene ratio、count 和 adjusted P value。
- `draw_network`：替换基因节点、类别、边和 fold-change。
- `draw_volcano`：替换 log fold change 与 P value。
- `draw_dotplot`：替换基因、细胞比例和平均表达。

输出同时包含 SVG、PDF 和 600 dpi PNG；SVG 保留可编辑文本。

