"""Panel F · 四类细胞谱系
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 F_color 与分类图例。source_data/embedding_display.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_F.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (axes, load_data, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L27–65
def draw_embeddings(fig):
    data=load_data()
    embedding(fig,data,'F',(551,677,164,169),.035)
    text(fig,702,785,'Class',20)
    palette=['#67ad6f','#edc532','#1976a4','#b15b95']
    for i,(label,c) in enumerate(zip(['Progenitor','Ex Neuron','Inh Neuron','Glia'],palette)):
        ax=axes(fig,(692,796+14*i,9,9));ax.scatter([.5],[.5],s=7,c=c,linewidths=0);ax.axis('off')
        text(fig,703,801+14*i,label,14)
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
    (letter, x, y) = ('F', 530, 657)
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
        fig.savefig(out / f"panel_F.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
