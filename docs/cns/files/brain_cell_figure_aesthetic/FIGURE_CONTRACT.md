# Figure contract

本次目标：复现参考图的单细胞多面板美学，不还原原论文的定量结果。

- 原型：asymmetric mixed-modality figure；四区结构，A 分类嵌入 / B marker 点图 / C 六个表达嵌入 / D 组间组成。
- 核心表达：同一套细胞类型颜色与空间坐标使四个面板读起来像一个整体；本次不提出生物学结论。
- 数据约定：未提供原始研究数据。A/C 用参考图彩色区域提取展示形状，再生成带固定随机种子的合成点及表达值；B/D 均为展示参数。它们不是真实 UMAP、表达量或组间差异。
- 后端：Python / Matplotlib，所有出图、导出与视觉 QA 均使用 Python。
- 版面：参考图比例 1440:970，白底，Arial，A–D 大写面板标记，黑色细线与近似原图配色。
- 导出：固定名 Fig1.pdf / Fig1.svg / Fig1.png / Fig1.tiff / Fig1_preview.png；PDF/SVG保留文字，密集散点栅格化。
- 可复现：保留脚本、提取后的形状坐标、模拟数值、style.json和QA记录。交付脚本不依赖原参考图的临时路径。
- 完整性：图内保留 synthetic demonstration 标识；不生成p值、不做统计推断。
- 复用：真实数据输入应提供二维嵌入、cell_type、六个基因表达、marker百分比/平均表达及组间比例。
