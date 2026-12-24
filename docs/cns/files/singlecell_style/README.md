# 单细胞图美学复现：Python 模板

这是一套参考配色和排版的**模拟数据视觉示例**，不是原论文结果复现。默认包含 8500 个淋巴细胞、10500 个髓系细胞，每组 8 个模拟样本。二维坐标由曲线与随机扰动生成，没有计算 UMAP；表达和小提琴分数均为人工模拟，不用于生物学结论。`sc / om / pv` 只沿用参考图的分组显示文本，不赋予组织含义。

## 已交付

- `Fig1.py`：主图绘制入口；`main()` 无参数，导入时不运行。
- `singlecell_data.py`：确定性模拟数据，默认 seed=73。
- `prepare_h5ad.py`：将处理好的 AnnData 接到同一绘图模板。
- `settings.json`：数据模式、点大小、图尺寸、分组顺序、显示归一化和输出分辨率。
- `style.json`：固定 HEX 配色、FeaturePlot 基因、簇名称、marker、标签左右位置。
- `Fig1.pdf / .svg`：文字保留为字体；点云栅格化，避免矢量文件过大。
- `Fig1.png / .tiff`：450 dpi；`Fig1_preview.png` 用于快速浏览。
- `data/`：两类细胞 CSV、模拟分数、每样本比例和组均值，另有来源 manifest。

图为 183 × 201 mm，适合检查双栏论文中的字号。这里未指定目标期刊，尚未完成该期刊投稿规范检查。

## 运行示例

在此目录打开终端：

```powershell
python Fig1.py
```

本机现有 Python 已有 numpy、pandas、matplotlib 和 scipy，模拟出图不需要 Scanpy。换电脑时可使用 `python -m pip install -r requirements.txt`。

## 视觉规则

1. **颜色与身份绑定**：淋巴 11 色、髓系 16 色；主图、柱图与小提琴使用相同簇色。配色近似来自参考图，字体和细节并非像素级复刻。
2. **主图密、小、无轮廓线**：白底，等比例坐标，隐藏坐标轴；标签外置，名称正体、marker 斜体，折线颜色跟随簇。
3. **FeaturePlot**：`viridis`；低值先画、高值后画。默认每个基因用自身 99% 分位数作上限，high/low 只表达相对颜色，不能用于跨基因的绝对表达比较。将 `expression_scale` 改成 `global` 可使用全图共同上限。
4. **比例**：先按样本计算当前谱系内部的簇百分比，再按组等权平均。不是直接把所有细胞合并当作生物学重复；各样本比例保存在 CSV 中。若某个样本在该谱系中完全没有细胞，无法计算其内部比例，因此不会进入该谱系均值。比例面板本身不展示样本间变异。
5. **小提琴**：默认每个比较 8 个模拟样本，平滑密度仅作风格示意；不计算或显示 p 值，不照抄原图 deconvolution 数值。

## 接入已有 Scanpy / AnnData 数据

准备好 `.h5ad` 中的 `obsm['X_umap']`、细胞谱系、亚群、分组、**生物学样本 ID**。这里不包括质控、整合、聚类或细胞类型判定流程。

实际导入需要 `anndata`，本机尚未安装；可执行 `python -m pip install -r requirements-h5ad.txt`。示例参数须按你的 `adata.obs` 字段和取值替换：

```powershell
python prepare_h5ad.py --input "processed.h5ad" --lineage-key lineage --lymphoid-values "T,NK" --myeloid-values "Myeloid" --cluster-key subtype --group-key condition --sample-key sample_id --expression-source X --output data_real
```

选择已完成归一化和 log 转换、仍非负的表达矩阵。若 `X` 是 scaled z-score，请改用对应层，例如 `--expression-source layer --layer lognorm`；`raw` 仅在你确认其中保存的是所需表达矩阵时使用。适配器不自动归一化，也不推断数据尺度。只对指定基因切片，不把全表达矩阵转成密集数组。默认使用人类基因符号；小鼠/Ensembl ID 需调整 `--lymphoid-genes`、`--myeloid-genes` 及 `style.json`。

之后修改 `settings.json`：

```json
{
  "data_mode": "csv",
  "data_dir": "data_real",
  "group_order": ["control", "treated"],
  "score_groups": ["control", "treated"],
  "score_file": null,
  "expression_scale": "per_gene_p99",
  "point_size": 1.6,
  "figure_width_mm": 183,
  "figure_height_mm": 201,
  "dpi": 450
}
```

再运行 `python Fig1.py`。真实模式保留输入坐标和簇标签，不自动套用示例的生物学亚群名称。基因缺失显示 not available，缺失值不会补为零。

如需外置真实注释，在对应谱系的 `style.json` 对象内加入 `real_annotations`，键为实际簇 ID：

```json
"real_annotations": {
  "T_memory": {"title": "Memory T cells", "markers": "IL7R, LTB", "side": "left"}
}
```

请使用已确认的注释和 marker。未知 ID 默认仅显示簇名；颜色按簇自然排序分配，超过预置色数时需要扩展 `colors`。e 面板的 `detail_features[].cluster` 也应改为你的实际簇 ID；找不到簇时显示全谱系，不强行对应。

默认真实模式不生成 score 图。要启用 c/g，提供一个样本级 CSV，并将 `score_file` 指向它：

```text
lineage,signature,cluster,group,sample_id,score
lymphoid,Signature A,T_memory,sc,donor_01,0.42
```

当前小提琴模板比较 `score_groups` 指定的两组，默认 `sc` 与 `om`；使用其他组名时修改 `settings.json` 即可。每簇每 signature 每样本一行，组内至少 2 个不同值才画密度；细胞级数值不能当作独立样本用于样本层面的统计。本模板不进行显著性检验。可以保留缺失 score 的占位面板，或按实际科学问题删去。

## 后续调整

- 点云更密：调大 `settings.json` 中的 `point_size`，不是改变坐标或数据。
- 字体和线宽：修改 `Fig1.py` 的 `set_style()` 与标注函数。
- 面板布局：修改 `main()` 中各绘图函数的 `[left, bottom, width, height]`，均为整张画布的相对坐标。
- 调色：改 `style.json`；图尺寸、基因上限、注释应结合真实数据重新检查。

项目会尝试交接 Tavotto；PDF 中的文字可提取，点云是栅格化图元。Tavotto 静态脚本连接和实际元素编辑能力应以交接报告和桌面界面为准，不能由 PDF 格式推断。
