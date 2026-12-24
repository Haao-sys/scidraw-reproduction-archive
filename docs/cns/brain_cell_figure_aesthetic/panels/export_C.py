"""Panel C · 六个 marker 的空间分布
点云按图形采样，表达量与细胞组成采用模拟值。 仅供版式参考。
修改位置见 xy、expression、genes 与 vmax。source_data/embedding_demo.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_C.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (BASE, configure_style, embedding_axis, figure_text, json, load_embedding, rect)


# Fig1.py · L154–176
def draw_panel_c(fig, style, data):
    xy, expr = data['xy'], data['expression']
    axes = []
    cmap = plt.get_cmap(style['expression_cmap'])
    for idx, (gene, max_value) in enumerate(zip(data['genes'], data['vmax'])):
        row, col = divmod(idx, 3)
        x, y = 20 + 302 * col, 496 + 248 * row
        ax = embedding_axis(fig, (x,y,240,214), (20,455), (431,20))
        ax.set_label(f'C | {gene}')
        scatter = ax.scatter(xy[:,0],xy[:,1],c=expr[:,idx],vmin=0,vmax=float(max_value),
                             cmap=cmap,s=.065,marker='o',linewidths=0,
                             rasterized=True)
        scatter.set_gid('expression_' + str(gene))
        figure_text(fig,x+120,y-13,str(gene),fontsize=8.2,fontstyle='italic',
                    ha='center',va='center')
        cax = fig.add_axes(rect(x+248,y+55,14,104))
        cax.set_label(f'C | {gene} expression scale')
        cb = fig.colorbar(scatter,cax=cax,ticks=[0,float(max_value)/2,float(max_value)])
        cb.set_ticklabels(['0.0',f'{float(max_value)/2:.1f}',f'{float(max_value):.1f}'])
        cb.outline.set_visible(False)
        cax.tick_params(length=0,pad=1.6,labelsize=6.25)
        axes.append(ax)
    return axes

def build_panel():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    configure_style(style)
    data = load_embedding(BASE)
    fig = plt.figure(figsize=style['canvas_inches'])
    draw_panel_c(fig, style, data)
    (letter, x, y) = ('C', 12, 463)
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
        fig.savefig(out / f"panel_C.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
