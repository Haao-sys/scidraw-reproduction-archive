"""Panel A · 神经元亚群与基因型
曲线、点云和统计标注来自参考图估读，未重新做统计检验。 仅供版式参考。
修改位置见 细胞簇显示点及基因型图例。source_data/display_geometry.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_A.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (HET, Rectangle, WT, canvas_axis, text, umap_arrows)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L26–40
def draw_panel_a(fig,data):
    points(fig,data,'A',(26,28,434,435),.12)
    umap_arrows(fig,57,446)
    text(fig,378,389,'36 clusters',23)
    text(fig,354,418,'98,797 nuclei',23)
    bar=canvas_axis(fig,(352,432,143,70),'A | reference sample-count key')
    for label,y,n,c in [('WT',443,8,WT),('Het',465,4,HET)]:
        text(fig,359,y,label,18)
        step=8.1 if label=='WT' else 11.2
        for i in range(n):
            bar.add_patch(Rectangle((392+i*step,y-8),step,15,facecolor=c,edgecolor='#444444',linewidth=.4))
        text(fig,392+n*step+4,y,'n='+str(n),18)
    bar.plot([392,459],[478,478],c='#333333',lw=.55)
    for xx in [392,451]:bar.plot([xx,xx],[478,484],c='#333333',lw=.55)
    text(fig,392,493,'0',18,ha='center');text(fig,451,493,'50k',18,ha='center')

# panel_embeddings.py · L13–17
def points(fig,data,key,box,size):
    ax=canvas_axis(fig,box,key+' | image-derived display points')
    xy=data[key+'_xy']
    ax.scatter(xy[:,0],xy[:,1],s=size,c=data[key+'_color'],edgecolors='none',rasterized=True)
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    from panel_embeddings import load_geometry
    draw_panel_a(fig, load_geometry())
    (letter, x, y) = ('A', 0, 0)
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
        fig.savefig(out / f"panel_A.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
