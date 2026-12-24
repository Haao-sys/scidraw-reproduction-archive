"""Panel I · Myt1l 归一化表达
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 I_color 与相对表达色标。source_data/embedding_display.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_I.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (LinearSegmentedColormap, axes, load_data, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L27–65
def draw_embeddings(fig):
    data=load_data()
    text(fig,1420,623,'Myt1l',23,ha='center')
    embedding(fig,data,'I',(1338,644,199,196),.03)
    cax=axes(fig,(1548,691,17,73),'I | relative image-color key')
    cm=LinearSegmentedColormap.from_list('reference_expression',['#42145d','#463379','#365c8d','#218f8d','#24b778','#91ca70'])
    gradient=np.linspace(0,1,256).reshape(-1,1)
    cax.imshow(gradient,cmap=cm,origin='lower',aspect='auto',interpolation='nearest');cax.axis('off')
    text(fig,1556.5,682,'High',14,ha='center');text(fig,1556.5,773,'Low',14,ha='center')
    text(fig,1583,728,'Normalized\nexpression',14,ha='center',rotation=90,linespacing=1)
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
    (letter, x, y) = ('I', 1310, 594)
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
        fig.savefig(out / f"panel_I.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
