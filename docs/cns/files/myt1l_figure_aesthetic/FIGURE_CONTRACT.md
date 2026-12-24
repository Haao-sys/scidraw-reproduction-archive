# Figure contract

目标：复现用户提供的胚胎脑单核测序 A–J Figure 的美学和图形结构，不提出生物学结论，不恢复原始研究数据。

- 后端：沿用当前图库已有的 Python / Matplotlib 科研绘图工作流。
- 画布：原参考 2000 × 1885，固定为 183 × 172.4775 mm；使用 1629 × 1536 设计坐标映射，禁止 tight crop 改变版式。
- 原型：schematic-led / asymmetric mixed-modality figure。A 技术流程，B QC，C 主嵌入，D 样本概览，E 混合指数，F 类别，G marker，H 细胞周期，I Myt1l，J 共享行的组成与周期比较。
- 保留 A–J 全部面板、原图颜色语义、WT/Het/KO 顺序与各自坐标轴范围；不给所有面板套相同尺度。
- C/F/G/H/I 以参考图的显示轮廓和纹理为美学依据；所有生成坐标是像素形状的重采样，不是原始 UMAP。图像取色不是实测基因表达或细胞周期。
- B/D/E/J 为示例数值或参考图视觉估计；p<0.05、#、* 等仅转录参考图的排版语法，绝不作为对示例数据的推断。数据及标注来源在 sidecar 文件披露，不新增破坏原布局的页脚。
- 输出：Fig1.pdf / Fig1.svg / Fig1.png / Fig1.tiff / Fig1_preview.png；600 dpi 成图，SVG 文字保留。密集散点可栅格化，轴、柱、标签、图例尽量矢量。
- QA：整图与分区放大；文字边界/轴范围/颜色/数据有限性检查；PDF 独立渲染；源脚本和数据保留并交接 Tavotto。
