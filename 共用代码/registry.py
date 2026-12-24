"""Template registry and data contracts shared by the CLI and the catalog."""
from dataclasses import dataclass

from comparisons import correlation, enrichment, gsea, heatmap, upset, venn2, volcano
from compound import (
    butterfly_violin, circular_heatmap_sets, circular_stems, composition_and_dumbbell,
    composition_with_pie, nested_bars, ridges_and_effects, running_score_with_volcano, subgroup_forest,
)
from measurements import (
    composition, density, distribution, lollipop, manhattan, radar, ridgeline, scatter, ternary, trend,
)
from structures import alluvial, geographic_surface, network, spatial_pies, swimmer, tree_tracks
from templates import bubble_heatmap, faceted_volcano, forest_table, raincloud, ring_embedding, volcano_and_terms


@dataclass(frozen=True)
class Template:
    title: str
    function: object
    primary: str
    fields: str
    options: dict
    extras: dict


TEMPLATES = {}


def add(key,title,fn,primary,fields,options=None,extras=None):
    TEMPLATES[key]=Template(title,fn,primary,fields,options or {},extras or {})


def cloud(data, *, ylabel="Measurement", colors=None, point_cap=250, seed=17):
    return raincloud({k:x.value for k,x in data.groupby("group",sort=False)},ylabel=ylabel,
                     colors=colors,point_cap=point_cap,seed=seed)


def faceted(data, *, panel_order=None, **kwargs):
    return faceted_volcano(data,panel_order=panel_order or list(data.panel.drop_duplicates()),**kwargs)


def markers(data, *, column_order=None, modules=None, value_label="Mean expression", **kwargs):
    if modules is None:
        modules={n:list(q.feature.drop_duplicates()) for n,q in data.groupby("module",sort=False)}
    return bubble_heatmap(data,column_order=column_order or list(data.column.drop_duplicates()),
                          modules=modules,value_label=value_label,**kwargs)


def forest(data, *, effect_label="Effect", interval_label="Effect [supplied range]", **kwargs):
    return forest_table(data,effect_label=effect_label,interval_label=interval_label,**kwargs)


def umap_ring(data, *, category_order=None, tracks=None, **kwargs):
    if tracks is None:
        from templates import PALETTE
        tracks={key:dict(zip(data[key].drop_duplicates(),PALETTE))
                for key in ("Condition","Batch") if key in data}
    return ring_embedding(data,category_order=category_order or list(data.category.drop_duplicates()),
                          tracks=tracks,**kwargs)


def volcano_terms(data, *, terms, comparison="Comparison", **kwargs):
    return volcano_and_terms(data,terms,comparison=comparison,**kwargs)


def geo(data, *, boundaries=None, facet=True):
    return spatial_pies(data,x_label="Longitude",y_label="Latitude",facet=facet,boundaries=boundaries)


add("raincloud","云雨图",cloud,"distribution","group, value")
add("faceted-volcano","多比较分面火山图",faceted,"differential","panel, effect, q, [label]")
add("volcano","标准火山图",volcano,"differential","effect, q, [label]")
add("volcano-hyperbolic","双曲阈值火山图",volcano,"differential","effect, q, [label]",{"mode":"hyperbolic","effect_cutoff":1.0})
add("volcano-zoom","局部放大火山图",volcano,"differential","effect, q, [label]",{"zoom":[.45,2.7,.8,4.8]})
add("volcano-enrichment","火山图与双向富集条形",volcano_terms,"differential","effect, p, q",
    extras={"terms":"terms"})
add("volcano-inset","火山图内嵌富集",volcano,"differential","effect, q, [label]",{"inset":True},{"terms":"terms"})
add("volcano-gsea","火山图与 GSEA 曲线",running_score_with_volcano,"differential","effect, q",extras={"ranks":"ranks"})
add("volcano-network","火山图与富集网络",network,"network","source, target, weight",{"mode":"volcano-network"},{"genes":"differential"})
add("marker-dotplot","基因模块分面气泡图",markers,"markers","module, feature, column, fraction, value")
add("forest-table","带数值表的森林图",forest,"forest","label, n, estimate, minimum, maximum, stat")
add("forest-subgroups","分组森林图",subgroup_forest,"forest","group, label, n, estimate, minimum, maximum, stat")
add("ring-umap","环形 UMAP 与外环注释",umap_ring,"embedding","x, y, category, [Condition, Batch]")
add("embedding","降维散点与分类",scatter,"scatter","x, y, [group]",{"x_label":"Embedding 1","y_label":"Embedding 2","equal":True})
add("ordination-marginal","排序图与边际箱线",scatter,"scatter","x, y, [group]",{"marginal":"box","x_label":"Axis 1","y_label":"Axis 2","ellipses":True})
add("scatter","分类散点或气泡图",scatter,"scatter","x, y, [group, size, xerr, yerr]")
add("scatter-marginal","散点加边际直方图",scatter,"scatter","x, y, [group, size, xerr, yerr]",{"marginal":"hist"})
add("scatter-zoom","局部放大散点",scatter,"scatter","x, y, [group, size]",{"zoom":[-1,2,-1,2]})
add("scatter-fit","散点拟合与可选残差",scatter,"scatter","x, y, [group]",{"fit":"linear","residual":True})
add("effect-quadrant","两比较效应象限",scatter,"scatter","x, y, [group]",{"diagonal":True,"x_label":"Effect 1","y_label":"Effect 2"})
add("model-recovery","真值与估计对照",scatter,"scatter","x, y, [group]",{"diagonal":True,"x_label":"Simulated truth","y_label":"Estimate"})
add("heatmap","数值矩阵热图",heatmap,"matrix","row, column, value")
add("heatmap-clustered","聚类热图及树状图",heatmap,"matrix","row, column, value",{"row_clusters":True,"col_clusters":True})
add("heatmap-marked","带标记的热图",heatmap,"matrix","row, column, value, [mark]",{"mode":"annotated"})
add("heatmap-table","带数值表的热图",heatmap,"matrix","row, column, value",{"mode":"table"})
add("heatmap-triangle","上下三角对照热图",heatmap,"square","row, column, value",{"mode":"triangle"},{"second":"square_second"})
add("heatmap-circular","环形热图",heatmap,"matrix","row, column, value",{"mode":"circular"})
add("heatmap-circular-upset","环形热图与 UpSet",circular_heatmap_sets,"matrix","row, column, value",extras={"sets":"sets"})
add("heatmap-circular-venn","环形热图与 Venn",circular_heatmap_sets,"matrix","row, column, value",{"mode":"venn"},{"sets":"sets2"})
add("correlation-matrix","相关矩阵与分布",correlation,"correlation","two or more numeric columns")
add("correlation-heatmap","相关矩阵热图",correlation,"correlation","two or more numeric columns",{"mode":"heatmap"})
add("correlation-clustered","相关性聚类热图",correlation,"correlation","two or more numeric columns",{"mode":"clustered"})
add("upset","UpSet 精确交集",upset,"sets","item, set")
add("venn","二元 Venn",venn2,"sets2","item, set")
add("enrichment-dot","富集气泡图",enrichment,"enrichment","term, effect, q, hits")
add("enrichment-bar","富集条形图",enrichment,"enrichment","term, effect, q, hits",{"mode":"bars"})
add("enrichment-dual","富集条形和命中数",enrichment,"enrichment","term, effect, q, hits",{"mode":"dual"})
add("gsea","GSEA 运行曲线",gsea,"ranks","rank, score, hit, [metric]")
add("box","箱线与原始点",distribution,"distribution","group, value, [facet]")
add("violin","小提琴与原始点",distribution,"distribution","group, value, [facet]",{"mode":"violin"})
add("paired-box","配对箱线和连线",distribution,"distribution","group, value, pair, [facet]",{"mode":"paired"})
add("group-bar","分组均值和原始点",distribution,"distribution","group, value, [facet]",{"mode":"mean_sd"})
add("butterfly-violin","蝶状小提琴图",butterfly_violin,"distribution_butterfly","feature, group, value")
add("stacked-bar","分组或分面堆积柱",composition,"composition","sample, category, value, [facet]")
add("stacked-dot","堆积气泡和总体饼图",composition_with_pie,"composition","sample, category, value")
add("stacked-butterfly","蝶状堆积柱",composition,"composition","sample, category, value, group",{"mode":"butterfly"})
add("stacked-dumbbell","堆积柱与哑铃图",composition_and_dumbbell,"composition","sample, category, value",extras={"effects":"effects"})
add("radial-bar","环状分组柱",composition,"composition","sample, category, value",{"mode":"radial"})
add("radial-inward","内向环状柱",composition,"composition","sample, category, value",{"mode":"inward"})
add("radial-pie","环状柱与总体饼图",composition_with_pie,"composition","sample, category, value",{"mode":"radial"})
add("radial-errorbar","环状柱与供给区间",circular_stems,"effects","label, value, [lower, upper]",{"mode":"bar"})
add("radial-lollipop","环状棒棒糖",circular_stems,"effects","label, value, [lower, upper]")
add("radial-line","环状点线图",circular_stems,"effects","label, value, [lower, upper]",{"mode":"line"})
add("dumbbell","哑铃图",lollipop,"effects","label, value, other",{"mode":"dumbbell"})
add("lollipop","棒棒糖效应图",lollipop,"effects","label, value")
add("nested-bars","双尺度嵌套柱",nested_bars,"effects","label, value, other")
add("trend","组别折线和供给误差带",trend,"trend","x, y, [group, lower, upper, sample, facet]",{"facet":True,"bands":True})
add("trend-errors","组别折线与供给误差棒",trend,"trend","x, y, [group, lower, upper, sample, facet]",{"facet":True,"bands":True,"mode":"errors"})
add("trend-smooth","插值平滑趋势",trend,"trend","x, y, [group, lower, upper, sample, facet]",{"facet":True,"smooth":True,"bands":True})
add("trend-bar","折线与柱形组合",trend,"trend","x, y, [group, lower, upper, sample, facet]",{"facet":True,"mode":"bar-line"})
add("ridge","分组或分面山脊图",ridgeline,"distribution","group, value, [facet]")
add("ridge-effects","山脊图和双向效应",ridges_and_effects,"distribution","group, value",extras={"effects":"effects"})
add("contour","二维密度等高线",density,"scatter","x, y",{"mode":"contour"})
add("density","填充密度图",density,"scatter","x, y")
add("density-marginal","联合密度及边际直方图",density,"scatter","x, y",{"mode":"marginal"})
add("ternary","三元图",ternary,"ternary","A, B, C, [group]")
add("radar","普通或分面的雷达图",radar,"radar","axis, group, value, [facet]",{"facet":True})
add("manhattan","基因组或 OTU 曼哈顿图",manhattan,"manhattan","chromosome, position, q")
add("network","加权相关或通讯网络",network,"network","source, target, weight",extras={"positions":"positions"})
add("chord","和弦式连接图",network,"network","source, target, weight",{"mode":"chord"})
add("network-outer-bars","网络及外圈条形",network,"network","source, target, weight",{"mode":"outer-bars"})
add("network-outer-dots","网络及外圈气泡",network,"network","source, target, weight",{"mode":"outer-dots"})
add("sankey","分层桑基图",alluvial,"flow","stage, source, target, weight")
add("alluvial","多层冲击图",alluvial,"flow","stage, source, target, weight",{"mode":"alluvial"})
add("tree","有根系统发育树",tree_tracks,"tree","parent, child, length")
add("tree-heatmap","系统发育树与热图",tree_tracks,"tree","parent, child, length",extras={"tips":"tips"})
add("tree-heatmap-bar","系统发育树、热图与条形",tree_tracks,"tree","parent, child, length",{"bars":True},{"tips":"tips"})
add("spatial-pie","空间分面散点饼图",spatial_pies,"spatial","site, x, y, category, value, [facet]",{"facet":True})
add("spatial","空间主类散点图",spatial_pies,"spatial","site, x, y, category, value, [facet]",{"pie":False})
add("geo-pie","地理坐标散点饼图",geo,"spatial","site, x, y, category, value, [facet]",extras={"boundaries":"boundary"})
add("swimmer","分组泳道图及事件标记",swimmer,"swimmer","subject, start, end, group, [event_at, ongoing]")


add("geo-surface","地理坐标三维分层表面",geographic_surface,"surface","x, y, value, [layer]")

add("tree-radial-heatmap","环形系统发育树与热图",tree_tracks,"tree","parent, child, length",{"radial":True},{"tips":"tips"})
add("tree-radial-bars","环形系统发育树、热图与外圈柱",tree_tracks,"tree","parent, child, length",{"radial":True,"bars":True},{"tips":"tips"})
