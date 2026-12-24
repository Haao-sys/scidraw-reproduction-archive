"""Panel k · 基因功能模块网络
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 NODE_SPEC、HUBS 与节点颜色。source_data/reference.png。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_k.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_network import (CATEGORIES, CROP_X, CROP_Y, Circle, H, HUBS, Normalize, PT, Rectangle, SCALE, ScalarMappable, W, _estimate_colours, _write_source_data, axes, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_network.py · L147–188
def draw_network(fig):
    nodes=_estimate_colours()
    _write_source_data(nodes)
    # One fixed geometric canvas preserves the reference's irregular network.
    ax=axes(fig,CROP_X,CROP_Y,881/SCALE,794/SCALE,'gene_network',off=True)
    ax.set(xlim=(0,881),ylim=(794,0),aspect='equal')
    for name,x,y,cat,extra,fc in nodes:
        for group in [cat]+([extra] if extra else []):
            hx,hy,_,_=HUBS[group]
            ax.plot([x,hx],[y,hy],color=CATEGORIES[group][1],lw=1.55*PT/SCALE*3,
                    alpha=.58,solid_capstyle='round',zorder=1)
    norm=Normalize(.52,1.72)
    cmap=plt.get_cmap('jet')
    for name,x,y,cat,extra,fc in nodes:
        ax.add_patch(Circle((x,y),8.0,facecolor=cmap(norm(fc)),edgecolor='none',zorder=3))
        ax.text(x,y,name,fontsize=8.8*PT,color='black',ha='center',va='center',zorder=6)
    # Neutral hubs mask line convergence and carry the six category names.
    for group,(x,y,r,label) in HUBS.items():
        ax.add_patch(Circle((x,y),r,facecolor='#d0d0d0',edgecolor='none',zorder=4))
        if group=='dna':
            ax.text(x-12,y-7,'Cdk13',fontsize=10*PT,ha='center',va='center',zorder=7)
            ax.text(x,y+16,label,fontsize=10.4*PT,fontweight='bold',ha='center',va='center',zorder=7)
        else:
            ax.text(x,y,label,fontsize=10.1*PT,fontweight='bold',ha='center',va='center',zorder=7,linespacing=.95)
    # The G2e3 label is visible below the cell-cycle hub in the reference.
    ax.text(451,538,'G2e3',fontsize=9*PT,ha='center',va='center',zorder=7)
    text(fig,936,984,'Gene category',size=13)
    for row,(key,(label,col)) in enumerate(CATEGORIES.items()):
        x,y=843,1004+16*row
        fig.add_artist(Rectangle((x/W,1-(y+6)/H),41/W,12/H,
                                transform=fig.transFigure,facecolor=col,edgecolor='none'))
        text(fig,889,y,label,size=13)
    # Separate narrow colour key, faithfully aligned to the left of the network.
    cax=axes(fig,878,1160,17,321,'network_colour_key')
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_ticks([.6,.8,1.0,1.2,1.4,1.6])
    cb.ax.yaxis.set_ticks_position('left')
    cb.ax.yaxis.set_label_position('left')
    cb.set_label('Fold change (non-gene 1)',fontsize=13*PT,labelpad=6*PT)
    cb.ax.tick_params(labelsize=13*PT,width=.4,length=3*PT,pad=3*PT)
    cb.outline.set_linewidth(.6)
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_network(fig)
    (letter, x, y) = ('k', 830, 972)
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
        fig.savefig(out / f"panel_k.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
