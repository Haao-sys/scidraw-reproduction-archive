# A–J Figure 美学复现

这是对用户提供的胚胎脑单核测序 Figure 的版式、颜色、字体、密度和标注语法复现。项目使用 Python / Matplotlib，固定画布为参考图比例 2000 × 1885，输出尺寸 183 × 172.4775 mm。

运行：

```powershell
python Fig1.py
```

生成 `Fig1.pdf`、`Fig1.svg`、600 dpi 的 `Fig1.png` / `Fig1.tiff`，以及 2000 × 1885 的 `Fig1_preview.png`。SVG/PDF 中轴、文字、图例和多数图元保持矢量；密集点云按图面需要栅格化。

文件职责：

- `Fig1.py`：统一入口和固定画布导出。
- `layout.py`：设计坐标、字体、色板和通用绘图函数。
- `panel_a.py`：Pool-and-split 技术流程。
- `panel_qc.py`：B、D、E 定量/质控小图。
- `panel_embeddings.py`：C、F、G、H、I 共用显示轮廓及 marker 图。
- `panel_j.py`：J 的 26 行、六列比较图。
- `prepare_embedding.py`：从参考图显示轮廓生成可复现的展示点云。
- `source_data/`：展示数据、参考图派生素材、来源说明和 QA 图。

数值边界：原始研究数据没有提供。C/F/G/H/I 的点云和颜色来自参考图的显示几何重采样；B/D/E/J 为视觉估计或固定种子合成的展示数值；J 中的 `p<0.05`、`#`、`*` 只复现参考图的排版位置，不是对合成数据计算出的统计结果。替换真实数据时，请保留列名和 `FIGURE_CONTRACT.md` 中的面板结构约束。

质量检查：`qa_check.py` 验证了画布比例、PNG/TIFF 分辨率、PDF 单页尺寸、SVG 可编辑文字和脚本编译；结果写入 `qa_report.json`，PDF 独立栅格化预览写入 `source_data/PDF_render_QA.png`。
