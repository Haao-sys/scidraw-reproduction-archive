# A–G 神经元 Figure 美学复现

参考图的固定画布比例、面板位置、点云形态、WT/Het 蓝色语义、GO 气泡、横向箱体和伪时间曲线均按原图重建。输出宽 183 mm、高 172.203 mm；提供 PDF/SVG、600 dpi PNG/TIFF 和 2000 × 1882 预览。

本项目是图像美学复现，不是数据分析复现。未提供原始单细胞数据：A/E 是参考图前景像素重采样得到的显示点；B 的 Nuclei/Genes 为可读值转录，其他量是图像估读；C/D 气泡面积和颜色为视觉估值；F/G 为显示位置估读。n、星号和 p<0.05 仅复现参考标记，未对示例数据执行检验。

## 运行

```powershell
python Fig1.py
python qa_figure.py
```

`Fig1.py` 提供无参数 `main()` 和 `build_figure()`；导入不自动导出或启动 Tavotto。首次缺少显示点文件时运行 `prepare_geometry.py`。依赖见 requirements.txt。

## 文件

- `layout.py`：固定坐标、Arial 字体、线宽、组别颜色。
- `panel_embeddings.py`：A/E 显示点、图例、轨迹与放大连接线。
- `panel_b.py`：细胞类型计数、比例、标准化变化、DEG 比较。
- `panel_go.py`：C/D 的 GO 点图与图例。
- `panel_trajectory.py`：F/G 的箱体和伪时间折线。
- `source_data/`：显示数据、来源说明和参考图。
- `qa/`、`qa_report.json`：分面板检查图、独立 PDF 渲染和导出检查。

PDF/SVG 中的文字、坐标、条形、箱体、GO 气泡和折线保留矢量。A/E 密集点云采用栅格化导出，可在源码中调整显示，不能视为独立生物细胞坐标。Tavotto 接入结果记录在 `tavottofile/handoff.json`，具体界面编辑能力以实际识别结果为准。

替换真实数据时保持类别顺序与共享坐标；使用真实样本数、误差定义、检验及校正结果替换参考统计标记。
