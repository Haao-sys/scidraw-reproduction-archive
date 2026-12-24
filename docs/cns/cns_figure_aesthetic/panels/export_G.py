"""Panel G · 治疗组与免疫亚群
数值为模拟示例，图中 p、q 标注只展示排版。 仅供版式参考。
修改位置见 g_box_data() 中八个亚群的分组数值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_G.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from figure_layout import (G_COLORS, G_LABELS, LOGICAL_DPI, SIZE, apply_style, axes, bracket, dot, g_box_data, label, panel, scatter_box, superscript)


# figure_layout.py · L341–364
def draw_g(fig,payload):
    xs=[233,409,585,762]
    titles=['CD4+ T cells','CD20+ B cells','Bfoc cells','Plasma cells',
            'CD8+ T cells','Myeloid cells (cDC,mono,macro)','CD56+ NK cells','CD16+ NK cells']
    limits=[(0,115),(-5,85),(-5,40),(-5,85),(0,100),(-5,160),(-.8,12),(-3,44)]
    ticks=[[0,50,100],[0,50],[0,20,40],[0,30,60],[0,50,100],[0,50,100],[0,5,10],[0,20,40]]
    labels={0:[(0,1,85,'0.16;0.64')],4:[(2,3,69,'0.14;0.28'),(4,6,69,'0.14;0.28')],
            5:[(1,3,109,'0.072;0.29')],7:[(5,7,32,'0.095;0.38')]}
    for i in range(8):
        row,col=divmod(i,4); x=xs[col]; top=535 if not row else 638
        title_y=536 if not row else 637
        title_text=superscript(titles[i])
        label(fig,x+3,title_y,title_text,size=10.6 if i!=5 else 9.3,va='bottom')
        ax=axes(fig,x,535 if not row else 638,147,78 if not row else 83,name=f'G_{i}')
        scatter_box(ax,payload[i],G_COLORS,1000+i,width=.6)
        ax.set_ylim(limits[i]); ax.set_yticks(ticks[i]); ax.set_xticks(range(8))
        ax.set_xticklabels(['']*8); ax.tick_params(axis='x',length=1.2)
        for a,b,y,text in labels.get(i,[]):
            bracket(ax,a,b,y,text,fontsize=4.5)
    label(fig,207,635,'Percentage (%)',size=10.5,rotation=90,ha='center')
    # Pair treatment columns with tiny colored markers, preserving the source order.
    for x,j in zip([235,313,395,452,521,626,731,822],[0,1,6,7,2,3,4,5]):
        dot(fig,x,741,G_COLORS[j],3.2)
        label(fig,x+5,741,G_LABELS[j],size=7.1)

def build_panel():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig, 'G', 192, 533)
    gspec=g_box_data()
    g=[p['values'] for p in gspec]
    draw_g(fig, g)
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
