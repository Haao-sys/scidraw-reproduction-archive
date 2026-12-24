"""Panel G · 祖细胞和神经元 marker
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 GENES 中八个基因的显示颜色。source_data/embedding_display.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_G.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (GENES, H, Rectangle, W, axes, load_data, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L27–65
def draw_embeddings(fig):
    data=load_data()
    labels=[('Progenitors',799,384,240),('IPCs',1047,384,244),
            ('Inhibitory Neurons',799,607,240),('Excitatory Neurons',1047,607,244)]
    for label,x,y,w in labels:
        fig.add_artist(Rectangle((x/W,1-(y+29)/H),w/W,29/H,transform=fig.transFigure,
                       facecolor='#D0D2D4',edgecolor='none'))
        text(fig,x+w/2,y+14.5,label,23,ha='center')
    for i,gene in enumerate(GENES):
        r,c=divmod(i,4);x=[800,922,1046,1171][c];y=452+223*r
        text(fig,x+58.5,y-20,gene,23,ha='center')
        embedding(fig,data,gene,(x,y,117,129),.028)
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
    (letter, x, y) = ('G', 758, 338)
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
        fig.savefig(out / f"panel_G.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
