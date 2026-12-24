"""Panel c · 标记基因表达分布
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 13 个基因、20 类细胞与表达轮廓。source_data/top_display_geometry.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_c.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_top import (CELL_TYPES, CENTERS, DATA, GENES, Polygon, ROW_LINES, Rectangle, W, axes, build_geometry, colormaps, np, text)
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
    # Panel c: thirteen rows, twenty columns, with reference-derived KDE forms.
    ax.add_patch(Rectangle((861.5,72.5),487,304.4,facecolor='none',
                          edgecolor='#555555',lw=.58,zorder=1))
    for yy in ROW_LINES:
        ax.plot([873.0,1336.5],[yy,yy],color='#4a4a4a',lw=.60,zorder=1)
    ax.plot([873,873],[ROW_LINES[0],ROW_LINES[-1]],color='#444444',lw=.60,zorder=1)
    ax.plot([1336.5,1336.5],[ROW_LINES[0],ROW_LINES[-1]],color='#444444',lw=.60,zorder=1)
    for row in range(13):
        for col in range(20):
            ax.add_patch(Polygon(data[f'body_{row}_{col}'],closed=True,
                facecolor=data[f'color_{row}_{col}'],edgecolor='none',zorder=2))
            ax.add_patch(Polygon(data[f'outline_{row}_{col}'],closed=True,
                fill=False,edgecolor='#363636',linewidth=.38,joinstyle='round',zorder=3))
        text(fig,853, (ROW_LINES[row]+ROW_LINES[row+1])/2,
             GENES[row],size=13.3,ha='right',fontstyle='italic',color='#222222')
    for cx,label in zip(CENTERS,CELL_TYPES):
        text(fig,cx,383,label,size=13,ha='right',va='center',rotation=90,
             rotation_mode='anchor',color='#222222')
    # Continuous legend as vector color strips, with live text and border.
    cmap=colormaps['jet']
    n=256
    for i in range(n):
        ax.add_patch(Rectangle((1246.6+99.5*i/n,38.5),99.5/n+.03,12.8,
            facecolor=cmap(i/(n-1)),edgecolor='none',zorder=3))
    ax.add_patch(Rectangle((1246.6,38.5),99.5,12.8,fill=False,edgecolor='#333333',lw=.5,zorder=4))
    for x,t in [(1246.6,'0'),(1337,'5')]:
        ax.plot([x,x],[51.3,55],color='#333333',lw=.45,zorder=4)
        text(fig,x,66,t,size=13,ha='center')
    text(fig,1296,11,'Median expression',size=13,ha='center')
    text(fig,1296,27,'in group',size=13,ha='center')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_top(fig)
    (letter, x, y) = ('c', 798, 0)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(763/1408*fw, fh-465/1408*fw, 1384/1408*fw, fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_c.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
