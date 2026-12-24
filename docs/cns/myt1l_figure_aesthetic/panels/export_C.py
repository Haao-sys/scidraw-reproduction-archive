"""Panel C · 单核转录组 UMAP
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 xy 与 color。source_data/embedding_display.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_C.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (axes, canvas_axis, load_data, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L27–65
def draw_embeddings(fig):
    data=load_data()
    embedding(fig,data,'C',(53,361,480,487),.10)
    a=canvas_axis(fig,(41,742,104,96),'C | UMAP direction arrows')
    for end in [(117,806),(71,760)]:
        a.annotate('',xy=end,xytext=(71,806),arrowprops=dict(arrowstyle='->',lw=.5,mutation_scale=4,shrinkA=0,shrinkB=0))
    text(fig,97,822,'UMAP1',17,ha='center')
    text(fig,56,781,'UMAP2',17,ha='center',rotation=90)
    return data

# panel_embeddings.py · L14–25
def embedding(fig,data,key,box,size=.07):
    ax=axes(fig,box,f'{key} | image-derived display point cloud')
    xy=data['xy']; color=data['color' if key=='C' else key+'_color']
    if key=='C':
        coords=xy; limits=(480,487)
    else:
        p=data[key+'_transform']
        coords=xy*np.array([p[0],p[1]])+np.array([p[2],p[3]])
        limits=box[2:]
    ax.scatter(coords[:,0],coords[:,1],c=color,s=size,linewidths=0,marker='o',rasterized=True)
    ax.set_xlim(0,limits[0]);ax.set_ylim(limits[1],0);ax.axis('off')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_embeddings(fig)
    (letter, x, y) = ('C', 0, 338)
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
        fig.savefig(out / f"panel_C.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
