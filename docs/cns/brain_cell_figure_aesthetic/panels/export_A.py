"""Panel A · 脑细胞类型与簇标注
点云按图形采样，表达量与细胞组成采用模拟值。 仅供版式参考。
修改位置见 xy、cell_type 与 cell_types。source_data/embedding_demo.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_A.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (BASE, Rectangle, configure_style, embedding_axis, figure_text, json, load_embedding, np, rect, splev, splprep)


# Fig1.py · L89–151
def draw_panel_a(fig, style, data):
    xy, types = data['xy'], data['cell_type']
    ax = embedding_axis(fig, (12, 20, 450, 420), (12, 462), (440, 20))
    ax.set_label('A | cell-type embedding')
    for idx, name in enumerate(data['cell_types']):
        selected = types == idx
        points = ax.scatter(xy[selected, 0], xy[selected, 1],
                            color=style['palette'][str(name)],
                            s=style['scatter_size'], linewidths=0,
                            marker='o', rasterized=True, zorder=2)
        points.set_gid('embedding_' + str(name))

    # A visual guide around the neuron islands; it carries no statistical meaning.
    contour = np.array([
        [204,177],[229,164],[243,143],[263,135],[272,111],[293,108],
        [312,124],[326,142],[348,145],[365,174],[382,213],[400,251],
        [420,268],[449,282],[460,302],[445,329],[421,345],[407,377],
        [376,401],[340,420],[299,434],[257,438],[227,433],[214,417],
        [207,389],[204,355],[204,317],[193,288],[182,259],[179,235],
        [186,209],[196,190],[204,177],
    ], dtype=float)
    knots, _ = splprep(contour.T, s=18, per=True)
    outline = np.array(splev(np.linspace(0, 1, 360), knots))
    ax.plot(outline[0], outline[1], color='#2E2E2E', lw=.48,
            linestyle=(0, (4.5, 4.8)), zorder=3)

    def direct_label(text, point, label_at, ha='left'):
        ax.annotate(text, xy=point, xytext=label_at, fontsize=7.4,
                    ha=ha, va='center', zorder=5,
                    arrowprops={'arrowstyle': '-', 'lw': .48,
                                'color': '#222222', 'shrinkA': 2, 'shrinkB': 1})

    direct_label('Astrocyte', (169,56), (81,37))
    direct_label('Vascular', (92,111), (67,77))
    direct_label('Microglia', (111,176), (44,191))
    direct_label('OPC', (366,89), (365,67))
    direct_label('Neuron', (387,202), (386,179))
    direct_label('Oligodendrocyte', (139,367), (75,388))
    ax.text(210,195,'Inhibitory',fontsize=7.2,ha='left',va='center',zorder=5)
    ax.text(299,282,'Excitatory',fontsize=7.2,ha='left',va='center',zorder=5)

    arrow_kwargs = dict(arrowstyle='-|>', mutation_scale=8.2,
                        color='#111111', lw=.9, shrinkA=0, shrinkB=0)
    ax.annotate('', xy=(120,410), xytext=(56,410), arrowprops=arrow_kwargs)
    ax.annotate('', xy=(56,346), xytext=(56,410), arrowprops=arrow_kwargs)
    ax.text(89,433,'UMAP1',ha='center',va='center',fontsize=7.2)
    ax.text(37,378,'UMAP2',ha='center',va='center',fontsize=7.2,rotation=90)

    legend = fig.add_axes(rect(473,61,140,347))
    legend.set_xlim(473,613)
    legend.set_ylim(408,61)
    legend.set_axis_off()
    legend.set_label('A | cell-type key')
    legend.text(477,77,'Major cell type:',fontsize=8.8,va='center')
    count = np.bincount(types, minlength=7)
    total = len(types)
    for idx, (name, y) in enumerate(zip(data['cell_types'], [106,149,191,234,278,321,365])):
        legend.add_patch(Rectangle((477,y-8),16,16,facecolor=style['palette'][str(name)],
                                   edgecolor='none'))
        legend.text(496,y,str(name),fontsize=7.1,ha='left',va='center')
        legend.text(496,y+17,f'({count[idx]:,}, {100 * count[idx] / total:.1f}%)',
                    fontsize=6.95,ha='left',va='center')
    return ax

def build_panel():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    configure_style(style)
    data = load_embedding(BASE)
    fig = plt.figure(figsize=style['canvas_inches'])
    draw_panel_a(fig, style, data)
    (letter, x, y) = ('A', 12, 12)
    figure_text(fig, x, y, letter, fontsize=style['panel_label_size'], fontweight='normal', ha='left', va='top')
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_A.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
