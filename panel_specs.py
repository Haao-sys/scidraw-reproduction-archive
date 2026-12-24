"""Panel provenance, labels and data requirements for the archived templates."""
from import_cns_templates import PACKAGES

# Letters follow the figures, including the lower-case labels.
LABELS = {
    'adipose_figure_aesthetic': """
a|队列特征与测序方法|矩阵|队列、组织来源、年龄、BMI、测序方法与整合指标
b|细胞亚群关联网络|网络图|节点、分类、坐标、节点大小和边
c|不同测序方法的细胞比例|条形图|按细胞类型和测序方法分组的样本比例
d|不同脂肪部位的细胞比例|条形图|按细胞类型和组织部位分组的样本比例
e|整合方法的 kBET 与 ARI|雷达图|RADAR_DATA 中的分层方式、方法与五个维度
""",
    'atf4_figure_aesthetic': """
a|基因型分布|嵌入图|a_xy 与 a_rgb 二维坐标和颜色
b|细胞亚群标注|嵌入图|b_xy、b_rgb、簇名称与引线
c|标记基因表达分布|小提琴图|13 个基因、20 类细胞与表达轮廓
d|未折叠蛋白反应 UPR|小提琴图|d 组轮廓及 UPR 分数范围
e|整合应激反应 ISR|小提琴图|e 组轮廓及 ISR 分数范围
f|DNA 损伤反应 DDR|小提琴图|f 组轮廓及 DDR 分数范围
g|氨基酸转运 AAT|小提琴图|g 组轮廓及氨基酸转运分数
h|过氧化物酶活性 PACT|小提琴图|h 组轮廓及过氧化物酶活性分数
i|NRF2 靶基因评分|小提琴图|i 组轮廓及 NRF2 target 分数
j|激活与抑制通路的 GO 富集|气泡图|GO_TERMS、基因比例、基因数与校正 P 值
k|基因功能模块网络|网络图|NODE_SPEC、HUBS 与节点颜色
l|差异表达与基因标注|火山图|展示点、分组颜色与标注位置
m|两组基因表达与检出比例|气泡图|基因名称、表达均值与阳性比例
""",
    'brain_cell_figure_aesthetic': """
A|脑细胞类型与簇标注|嵌入图|xy、cell_type 与 cell_types
B|七类脑细胞的 marker 表达|气泡图|marker_demo.csv 中的表达比例和平均表达量
C|六个 marker 的空间分布|表达图|xy、expression、genes 与 vmax
D|Control 与 AD 细胞组成|堆叠柱图|composition_demo.csv 中各组样本的细胞组成
""",
    'clustered_heatmap_aesthetic': """
B1|下调基因 · Inter vs Low|热图|down_inter_low 矩阵、行树与 log₂FC 色标
B2|下调基因 · High vs Inter|热图|down_high_inter 矩阵、行树与 log₂FC 色标
B3|上调基因 · Inter vs Low|热图|up_inter_low 矩阵、行树与 log₂FC 色标
B4|上调基因 · High vs Inter|热图|up_high_inter 矩阵、行树与 log₂FC 色标
""",
    'cns_figure_aesthetic': """
D|治疗前后免疫细胞比例|箱线图|d_box_data() 中四类细胞的样本比例
E|配对样本组成与临床注释|堆叠柱图|e_composition_data() 中的组成与分层轨道
F|免疫细胞分群|嵌入图|f_embedding_data() 的二维坐标和细胞名称
G|治疗组与免疫亚群|箱线图|g_box_data() 中八个亚群的分组数值
H|预测指数与治疗指数|排序点图|h_index_data() 中治疗、细胞类型和指数
""",
    'fabp7_organoid_figure': """
A|类脑器官与单细胞测序|流程图|A_clusters、Captions、Images
B|类脑器官细胞分群|嵌入图|B_UMAP 与 Cell_types
C|敲低组差异基因分布|差异散点图|C_DEG 中的 cell_type、gene、log2FC、label
D|细胞类型与标记基因|气泡图|D_markers 中的 log2FC 和 neglog10_FDR
E|SFARI 基因与差异基因交集|韦恩图|E_counts 中七个互斥区域的计数
F|差异基因与评分基因交叠|气泡图|F_overlap 中的 log2FC 和 neglog10_FDR
G|下调基因的 GO 富集|气泡图|G_GO 中的 term、gene_ratio、gene_count、p_value
H|对照与 ASD 类脑器官|流程图|Captions 与 Images 中的 H 组图位
I|GFP 纤维分割与长度|显微图与定量|Images、Measurements、Samples、Charts 的 I 组
J|NESTIN 与纤维长度|显微图与定量|Images、Measurements、Samples、Charts 的 J 组
K|SOX2 与 Ki67 共标|显微图与定量|Images、Measurements、Samples、Charts 的 K 组
L|SOX2 与 TBR1 共标|显微图与定量|Images、Measurements、Samples、Charts 的 L 组
""",
    'h3k36me3_figure_aesthetic': """
a|CUT&Tag · Abcam|信号曲线|profile_curves() 的 WT、Setd2 KO 和 IgG 信号
b|WT、Setd2 KO 与 IgG|热图|heat_data() 的三组排序信号
c|CUT&Tag · Active Motif|信号曲线|profile_curves() 中的 active 信号
d|组蛋白修饰与表达量|热图|三组修饰信号与 Expression 色带
e|N-ChIP-Rx 信号|信号曲线|profile_curves() 中的 chiprx 信号
f|X-ChIP-Rx 信号|信号曲线|profile_curves() 中的 xchiprx 信号
g|Cul1、Tra2a 与 Gars 位点|基因组轨道|draw_tracks() 中的坐标、信号与基因模型
h|抗体标记与建库示意|流程图|workflow() 中的图形和文字
i|处理组 Pol II 密度|信号曲线|各处理组沿 TSS 至 TES 的 Pol II 信号
j|处理组 H3K36me3 密度|信号曲线|各处理组沿 TSS 至 TES 的 H3K36me3 信号
k|处理组与基因组位点|基因组轨道|按处理分组的位点与多层信号轨道
""",
    'myt1l_figure_aesthetic': """
A|胚胎脑细胞核分离与分池|流程图|样本图标、反应板与条形码
B|细胞核数、基因数和 UMI|质控图|各基因型的核计数与箱线统计
C|单核转录组 UMAP|嵌入图|xy 与 color
D|各基因型的细胞核数|条形图|三个基因型的重复样本数值
E|基因型混合度 iLISI|密度图|混合度得分与频率
F|四类细胞谱系|嵌入图|F_color 与分类图例
G|祖细胞和神经元 marker|表达图|GENES 中八个基因的显示颜色
H|细胞周期阶段|嵌入图|H_color 与各阶段配色
I|Myt1l 归一化表达|表达图|I_color 与相对表达色标
J|细胞亚群比例与周期分布|条形图|亚群、基因型、比例、标准化值与周期分组
""",
    'myt1l_neuron_figure_aesthetic': """
A|神经元亚群与基因型|嵌入图|细胞簇显示点及基因型图例
B|细胞核、基因数与差异基因|条形图|亚群、计数、比例和差异基因个数
C|MYT1L 激活基因的 GO 富集|气泡图|GO 条目、神经元亚型、GeneRatio 和校正 P 值
D|MYT1L 抑制基因的 GO 富集|气泡图|GO 条目、神经元亚型、GeneRatio 和校正 P 值
E|兴奋性神经元拟时序|嵌入图|轨迹坐标、拟时序色阶与放大区域
F|不同亚群的拟时序分布|箱线图|各组上下须、四分位数与中位数
G|神经元拟时序趋势|信号曲线|两组轨迹的横坐标与曲线值
""",
    'singlecell_style': """
a|淋巴细胞分群与标记基因|嵌入图|lymphoid 细胞表、标签、调色板和 features
b|淋巴细胞亚群组成|堆叠柱图|lymphoid 的样本分组和各簇比例
c|淋巴细胞功能评分|小提琴图|lymphoid 的 signature、cluster、group 和 score
d|髓系细胞分群与标记基因|嵌入图|myeloid 细胞表、标签、调色板和 features
e|髓系亚群局部表达|表达图|myeloid 的 detail_features 与亚群坐标
f|髓系细胞亚群组成|堆叠柱图|myeloid 的样本分组和各簇比例
g|髓系细胞功能评分|小提琴图|myeloid 的 signature、cluster、group 和 score
""",
    'zbtb10_figure_aesthetic': """
A|上下调基因与 GPX4 标记|火山图|volcano_data() 的倍数变化和显著性坐标
B|GO 功能分类与富集程度|条形图|BP、CC、MF 分组、校正 P 值和基因计数
C|IgG 与 ZBTB10 信号|热图|heatmap_data() 的两组 TSS 信号
D|FerrDb、CUT&Tag 与 RNA-seq|韦恩图|三组基因的区域计数与交集标签
E|GPX4 位点与结合信号|基因组轨道|基因坐标、信号和转录本模型
F|IP 与 IgG 富集量|条形图|REPLICATES 中 F 组的重复值
G|过表达组报告基因活性|条形图|REPLICATES 中 G 组的重复值
H|敲低组报告基因活性|条形图|REPLICATES 中 H 组的重复值
I|启动子突变与报告基因活性|条形图|启动子序列示意、构建体和各组活性
J|铁死亡相关蛋白条带|蛋白印迹|参考条带图位、蛋白名称和分子量
""",
}
assert set(LABELS) == set(PACKAGES)
KEYS = tuple(LABELS)
ALIASES = {
    "嵌入图":"umap tsne 降维 聚类 细胞注释 scatter", "表达图":"featureplot 表达 基因 umap marker",
    "小提琴图":"violin vlnplot", "堆叠柱图":"stacked bar 细胞比例 组成 柱状图",
    "气泡图":"dotplot bubble 点图", "热图":"heatmap 聚类", "箱线图":"boxplot 箱形图",
    "信号曲线":"折线图 line profile", "网络图":"network", "火山图":"volcano 差异基因 deg",
    "条形图":"bar 柱状图", "韦恩图":"venn 交集", "雷达图":"radar",
    "基因组轨道":"genome track 浏览器", "流程图":"workflow schematic 示意图",
    "质控图":"qc 质量控制", "蛋白印迹":"western blot wb", "显微图与定量":"荧光 microscopy",
}
NOTES = [
    "队列和网络使用演示数值。", "显示点与轮廓来自参考图估读，网络连线为示意。",
    "点云按图形采样，表达量与细胞组成采用模拟值。", "原图 B 的四个矩阵按从左到右编号，分图共用原色标。色格为图像估值。",
    "数值为模拟示例，图中 p、q 标注只展示排版。",
    "示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。",
    "信号为模拟示例。", "点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。",
    "曲线、点云和统计标注来自参考图估读，未重新做统计检验。",
    "默认使用模拟坐标和分数。真实数据可由 prepare_h5ad.py 接入。",
    "定量值和统计标签为演示内容。J 使用参考图中的条带。",
]
def required(i, key):
    sd = "source_data/"
    if i == 1:
        file = ("top_display_geometry.npz" if key in "abc" else "violin_image_outlines.npz" if key in "defghi"
                else {"k":"reference.png", "l":"volcano_display_pixels.csv"}.get(key))
        return [sd+file] if file else []
    if i == 2 and key in "AC":
        return [sd+"embedding_demo.npz"]
    if i == 3:
        return [sd+s for s in ("image_estimates.csv","palette.json","dendrogram_traces.json")]
    if i == 5:
        return ["Figure_data.xlsx", "images/"]
    if i == 7 and key in "ACFGHI":
        return [sd+("reference.png" if key=="A" else "embedding_display.npz")]
    if i == 8:
        table = {"A":"display_geometry.npz", "B":"panel_b_display.json", "C":"panel_c_go.csv",
                 "D":"panel_d_go.csv", "E":"display_geometry.npz", "F":"panel_f_box_estimates.csv",
                 "G":"panel_g_im_l2_4_curve.csv panel_g_im_exn1_curve.csv"}
        return [sd+s for s in table[key].split()]
    if i == 10 and key == "J":
        return ["assets/reference.png"]
    return []

def panels(i):
    for line in LABELS[KEYS[i]].strip().splitlines():
        key, title, kind, edit = line.split("|")
        yield dict(id=key, title=title, kind=kind, edit=edit, inputs=required(i,key),
                   terms=ALIASES.get(kind, "") + (" pseudotime 轨迹" if "拟时序" in title else ""))
