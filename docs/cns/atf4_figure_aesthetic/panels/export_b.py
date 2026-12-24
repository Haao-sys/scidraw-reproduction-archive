"""Panel b · 细胞亚群标注
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 b_xy、b_rgb、簇名称与引线。source_data/top_display_geometry.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_b.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_top import (DATA, PT, W, axes, build_geometry, np, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_top.py · L80–148
def draw_top(fig):
    if DATA.exists():
        with np.load(DATA) as z:
            data={key:z[key] for key in z.files}
    else:
        data=build_geometry()
    # A common display-coordinate drawing surface preserves original spacing.
    ax=axes(fig,0,0,W,465,name='top_display_geometry',off=True)
    ax.set_xlim(0,W);ax.set_ylim(465,0)
    for key in ['b']:
        xy=data[key+'_xy']
        ax.scatter(xy[:,0],xy[:,1],c=data[key+'_rgb'],s=(1.20*PT)**2,
                   edgecolors='none',linewidths=0,rasterized=False,zorder=2)
    text(fig,601.5,70,'Cell type cluster',size=13.5,ha='center')
    # Direct labels plus the short leaders that occur in the source figure.
    labels=[
      ('Int1',600,89,579,117),('Int3',492,117,497,145),
      ('Int2',452,184,474,201),('Mesenchyme',575,168,None,None),
      ('RG2',686,161,None,None),('RG4',632,190,None,None),
      ('Pericyte',606,219,582,242),('Other2',530,232,559,246),
      ('Other1',647,235,None,None),('RG3',716,241,None,None),
      ('Microglia',423,260,433,243),('Ext2',488,283,483,264),
      ('Neuroblast2',621,265,597,268),('RG1',737,272,722,290),
      ('Neuron',463,337,496,316),('RG6',619,338,609,318),
      ('Blood',699,366,682,349),('Ext1',496,385,522,355),
      ('Neuroblast1',563,397,575,371),('RG5',647,423,636,391)]
    for label,x,y,tx,ty in labels:
        if tx is not None:
            # Text stays separate and editable; leaders are ordinary lines.
            dx,dy=tx-x,ty-y
            f=min(1.,10/max(abs(dy),abs(dx),1))
            ax.plot([x+dx*f,tx],[y+dy*f,ty],color='#555555',lw=.38,zorder=3)
        text(fig,x,y,label,size=13.4,ha='center',color='#222222')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_top(fig)
    (letter, x, y) = ('b', 412, 0)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(386/1408*fw, fh-465/1408*fw, 776/1408*fw, fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_b.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
