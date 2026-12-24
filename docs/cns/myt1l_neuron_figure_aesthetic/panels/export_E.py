"""Panel E · 兴奋性神经元拟时序
曲线、点云和统计标注来自参考图估读，未重新做统计检验。 仅供版式参考。
修改位置见 轨迹坐标、拟时序色阶与放大区域。source_data/display_geometry.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_E.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_embeddings import (FancyArrowPatch, axes, canvas_axis, make_interp_spline, np, text, umap_arrows)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_embeddings.py · L42–66
def draw_panel_e(fig,data):
    points(fig,data,'E_inset',(50,1086,244,245),.07)
    umap_arrows(fig,90,1316,.85)
    points(fig,data,'E_zoom',(182,1110,413,420),.19)
    overlay=canvas_axis(fig,(150,1090,457,442),'E | trajectory and zoom connectors')
    contour=np.array([[170,1292],[187,1266],[194,1247],[211,1234],[213,1207],
        [238,1184],[247,1175],[238,1167],[245,1155],[260,1155],[270,1170],
        [270,1188],[282,1212],[289,1236],[280,1250],[258,1259],[234,1267],
        [222,1264],[214,1270],[221,1282],[210,1289],[186,1296],[170,1292]])
    overlay.plot(contour[:,0],contour[:,1],c='#555555',lw=.6,ls=(0,(5,4)))
    overlay.plot([263,469],[1159,1114],c='#555555',lw=.55,ls=(0,(5,5)))
    overlay.plot([171,178],[1297,1500],c='#555555',lw=.55,ls=(0,(5,5)))
    text(fig,277,1138,'Excitatory neurons',24,rotation=12,rotation_mode='anchor')
    control=np.array([[496,1150],[505,1187],[512,1231],[509,1266],[493,1306],
        [464,1328],[422,1335],[385,1337],[348,1360],[316,1399],
        [294,1440],[282,1477],[294,1490],[327,1501]])
    distance=np.r_[0,np.cumsum(np.linalg.norm(np.diff(control,axis=0),axis=1))]
    sm=make_interp_spline(distance,control,k=3)(np.linspace(0,distance[-1],280))
    overlay.plot(sm[:,0],sm[:,1],c='#262626',lw=2.2,ls=(0,(2.0,2.2)),solid_capstyle='butt',dash_capstyle='butt')
    overlay.add_patch(FancyArrowPatch((310,1497),(338,1505),arrowstyle='-|>',mutation_scale=15,
                           linewidth=1.7,color='#222222'))
    text(fig,460,1465,'Pseudotime',21)
    ax=axes(fig,(474,1479,84,25),'E | pseudotime color scale')
    ax.imshow(np.linspace(0,1,256)[None,:],cmap='plasma',aspect='auto',interpolation='nearest');ax.axis('off')
    text(fig,478,1519,'0',19,ha='center');text(fig,550,1519,'30',19,ha='center')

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
    draw_panel_e(fig, load_geometry())
    (letter, x, y) = ('E', 0, 1050)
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
        fig.savefig(out / f"panel_E.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
