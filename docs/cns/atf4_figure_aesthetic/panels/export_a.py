"""Panel a · 基因型分布
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 a_xy 与 a_rgb 二维坐标和颜色。source_data/top_display_geometry.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_a.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_top import (CONTROL, DATA, MUTANT, PT, W, axes, build_geometry, np, text)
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
    for key in ['a']:
        xy=data[key+'_xy']
        ax.scatter(xy[:,0],xy[:,1],c=data[key+'_rgb'],s=(1.20*PT)**2,
                   edgecolors='none',linewidths=0,rasterized=False,zorder=2)
    # Two genotype entries with editable gene notation.
    ax.scatter([251.5,251.5],[70.7,88],s=(6.2*PT)**2,
               c=['#F8766D','#00BFC4'],edgecolors='none',zorder=3)
    text(fig,257,70.7,CONTROL,size=13.5,color='#222222')
    text(fig,257,88,MUTANT,size=13.5,color='#222222')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_top(fig)
    (letter, x, y) = ('a', 12, 0)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(0/1408*fw, fh-465/1408*fw, 380/1408*fw, fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_a.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
