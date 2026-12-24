"""Panel H · 细胞周期阶段
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 H_color 与各阶段配色。source_data/embedding_display.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_H.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (CYCLE, axes, load_data, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L27–65
def draw_embeddings(fig):
    data=load_data()
    text(fig,1419,383,'Cell cycle',23,ha='center')
    embedding(fig,data,'H',(1338,403,199,196),.025)
    for i,(label,c) in enumerate(zip(['G2M','S','G1/G0'],[CYCLE[2],CYCLE[1],CYCLE[0]])):
        a=axes(fig,(1518,409+23*i,14,14))
        a.scatter([.5],[.5],s=10,c=c,edgecolors='#444444',linewidths=.4);a.axis('off')
        text(fig,1540,416+23*i,label,23)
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
    (letter, x, y) = ('H', 1310, 338)
    panel(fig, letter, x, y)
    return fig

def export(dpi=720, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_H.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
