"""Panel f · DNA 损伤反应 DDR
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 f 组轮廓及 DDR 分数范围。source_data/violin_image_outlines.npz。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_f.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_violins import (BASE, CELL_TYPES, CORAL, H, PANELS, PT, Rectangle, TEAL, W, axes, extract_outlines, group_legend, np, simple_axis, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_violins.py · L100–131
def draw_violins(fig):
    path = BASE/'source_data'/'violin_image_outlines.npz'
    outlines = dict(np.load(path)) if path.exists() else extract_outlines()
    result={}
    for key,p in [('f', PANELS['f'])]:
        x,y,w,h=p['rect']
        ax=axes(fig,x,y,w,h,name=f'panel_{key}_violin')
        ax.set_xlim(-.55,19.55)
        ax.set_ylim(*p['ylim'])
        for j,cell in enumerate(CELL_TYPES):
            arr=outlines[f'{key}_{j:02d}']
            center=float(outlines[f'{key}_{j:02d}_center'][0])
            yy,lw,rw=arr.T
            kw=dict(edgecolor='#626969',linewidth=.72*PT,zorder=2)
            ax.fill_betweenx(yy,center-lw,center,facecolor=CORAL,**kw)
            ax.fill_betweenx(yy,center,center+rw,facecolor=TEAL,**kw)
        ax.set_xticks(range(20),CELL_TYPES,rotation=90)
        ax.set_yticks(p['ticks'])
        ax.set_yticklabels([f'{v:g}' for v in p['ticks']])
        ax.set_ylabel(p['ylabel'],fontsize=13*PT,labelpad=3.5*PT)
        simple_axis(ax)
        ax.tick_params(axis='x',length=3*PT,pad=2.6*PT,labelsize=13*PT)
        ax.tick_params(axis='y',length=3*PT,pad=2.8*PT,labelsize=13*PT)
        ax.spines[['left','bottom']].set_linewidth(.95*PT)
        text(fig,*p['title_xy'],p['title'],size=13.3,ha='center')
        group_legend(fig,*p['legend_xy'],size=13,dy=18)
        result[key]=ax
    # Preserve the reference's broken rectangular highlight around RG1–RG6.
    fig.add_artist(Rectangle((1014/W,1-669/H),120/W,165/H,
                   transform=fig.transFigure,fill=False,edgecolor='#FF2449',
                   linewidth=1.65*PT,linestyle=(0,(10,17)),clip_on=False,zorder=8))
    return result

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_violins(fig)
    (letter, x, y) = ('f', 937, 469)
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
        fig.savefig(out / f"panel_f.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
