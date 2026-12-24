"""Panel D · MYT1L 抑制基因的 GO 富集
曲线、点云和统计标注来自参考图估读，未重新做统计检验。 仅供版式参考。
修改位置见 GO 条目、神经元亚型、GeneRatio 和校正 P 值。source_data/panel_d_go.csv。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_D.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_go import (PT, _read, axes, mpl, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_go.py · L98–123
def draw_panel_d(fig):
    text(fig, 1289, 603, 'GO:BP MYT1L-repressed genes (P1)',
         24, ha='center')
    terms = [
        'negative regulation of endocytosis',
        'regulation of response to oxidative stress',
        'axon guidance',
        'neuron projection guidance',
        'axonogenesis',
        'negative regulation of dendrite development',
        'positive regulation of axonogenesis',
        'positive regulation of nervous system development',
        'positive regulation of glycolytic process',
        'positive regulation of interferon-beta production',
        'negative regulation of trans-synaptic signaling',
        'synaptic transmission, glutamatergic',
        'retrograde trans-synaptic signaling',
        'presynaptic modulation of chemical synaptic transmission',
    ]
    categories = ['D1 InhN', 'Im L2–4 ExN', 'L5 ExN', 'L6 ExN', 'Sst InhN']
    ax = _dotplot(fig, 'D', [1281, 631, 211, 339], terms, categories)
    ax.set_xlim(-.65, 4.75)
    ax.set_ylim(13.9, -1.)
    _legends(fig, 1513, 646, [16, 20, 23, 26],
             [678, 704, 732, 764], 859)
    return ax

# panel_go.py · L26–50
def _dotplot(fig, name, box, terms, categories):
    rows = _read(name)
    ax = axes(fig, box, name=f'panel_{name}_go')
    ax.set_xlim(-.7, 4.75)
    ax.set_ylim(len(terms)-.25, -.85)
    ax.set_xticks(np.arange(len(categories)), labels=categories,
                  rotation=90, fontsize=19*PT)
    ax.set_yticks(np.arange(len(terms)), labels=terms, fontsize=18*PT)
    ax.set_xticks(np.arange(-.5, 4.6, .5), minor=True)
    ax.tick_params(axis='both', length=3*PT, width=.55,
                   pad=7*PT, which='major')
    ax.tick_params(axis='x', which='minor', length=0)
    ax.grid(which='major', color='#E9E9E9', linewidth=.28, zorder=0)
    ax.grid(which='minor', axis='x', color='#F3F3F3', linewidth=.24, zorder=0)
    for side in ax.spines.values():
        side.set_visible(True)
        side.set_linewidth(.35)
        side.set_color('#717171')
    ax.scatter([row['column_index'] for row in rows],
               [row['row_index'] for row in rows],
               s=[(row['display_diameter_px']*PT)**2 for row in rows],
               c=[row['p_adjust'] for row in rows],
               cmap='viridis', norm=mpl.colors.Normalize(.001, .05),
               edgecolors='#2E2E2E', linewidths=.35, zorder=3)
    return ax

# panel_go.py · L53–74
def _legends(fig, x, y, diameters, ratio_ys, color_y):
    text(fig, x, y, 'GeneRatio', 19)
    ratio_ax = axes(fig, [x, ratio_ys[0]-18, 89,
                         ratio_ys[-1]-ratio_ys[0]+36],
                    name=f'go_size_legend_{x}')
    ratio_ax.set_xlim(x, x+89)
    ratio_ax.set_ylim(ratio_ys[-1]+18, ratio_ys[0]-18)
    ratio_ax.axis('off')
    for ratio, cy, diameter in zip([.25, .5, .75, 1.], ratio_ys, diameters):
        ratio_ax.scatter([x+20], [cy], s=(diameter*PT)**2,
                         color='black', linewidths=.3, zorder=3)
        text(fig, x+49, cy, f'{ratio:.2f}', 19)
    text(fig, x, color_y-23, 'p.adjust', 19)
    color_ax = axes(fig, [x+6, color_y, 30, 66],
                    name=f'go_colour_legend_{x}')
    gradient = np.linspace(.001, .05, 256).reshape(-1, 1)
    color_ax.imshow(gradient, cmap='viridis', origin='lower',
                    vmin=.001, vmax=.05, aspect='auto',
                    extent=[0, 1, .001, .05], interpolation='bilinear')
    color_ax.axis('off')
    text(fig, x+44, color_y+3, '0.05', 19)
    text(fig, x+44, color_y+66, '1E-3', 19)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_d(fig)
    (letter, x, y) = ('D', 774, 578)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_D.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
