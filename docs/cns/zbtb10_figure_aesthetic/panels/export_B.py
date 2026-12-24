"""Panel B · GO 功能分类与富集程度
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 BP、CC、MF 分组、校正 P 值和基因计数。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_B.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_discovery import (FancyBboxPatch, GOLD, GO_TERMS, H, INK, LAVENDER, MINT, PT, W, axes, np, save_csv, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_discovery.py · L119–159
def draw_enrichment(fig):
    ax=axes(fig,597,19,663,671,'B_enrichment')
    values=[3.45,3.85,4.23,8.10,8.36,2.30,3.95,7.10,4.05,8.85,
            2.88,4.00,3.64,3.80,4.42]
    counts=[58,62,67,100,62,45,30,64,71,25,42,32,9,28,64]
    ys=np.arange(15)[::-1]
    colors=[GOLD]*5+[LAVENDER]*5+[MINT]*5
    ax.barh(ys,values,height=.58,color=colors,edgecolor='none',zorder=1)
    for y,label in zip(ys,GO_TERMS):
        ax.text(.36,y,label,va='center',ha='left',fontsize=23*PT,clip_on=False,zorder=5)
    # A separate count column is intentionally left of the zero line.
    for y,n,color in zip(ys,counts,colors):
        ax.scatter(-.38,y,s=(np.sqrt(n)*3.45*PT)**2,c=color,
                   edgecolors=INK,linewidths=.6,clip_on=False,zorder=7)
    ax.set_xlim(0,10)
    ax.set_ylim(-.85,14.45)
    ax.set_xticks(np.arange(0,11,2))
    ax.set_yticks([])
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['left','bottom']].set_color('#929292')
    ax.spines[['left','bottom']].set_linewidth(.65)
    ax.tick_params(axis='x',color='#929292',pad=2)
    ax.set_xlabel('-log10(p.adjust)',fontsize=21*PT,fontweight='bold',labelpad=0)
    # Category strips align to five consecutive rows, with source-like gaps.
    for label,top,height,color in [('BP',31,200,GOLD),('CC',247,199,LAVENDER),
                                  ('MF',473,198,MINT)]:
        patch=FancyBboxPatch((505/W,1-(top+height)/H),31/W,height/H,
                              boxstyle='round,pad=0,rounding_size=0.003',
                              transform=fig.transFigure,facecolor=color,edgecolor='none')
        fig.add_artist(patch)
        text(fig,520.5,top+height/2,label,size=17,fontweight='bold',ha='center')
    text(fig,1159,536,'Count',size=17)
    from matplotlib.lines import Line2D
    for y,n,label in [(568,9,'9.00'),(598,30,'30.00'),(636,100,'100.00')]:
        fig.add_artist(Line2D([1183/W],[1-y/H],transform=fig.transFigure,
                             marker='o',markersize=np.sqrt(n)*3.45*PT,
                             markerfacecolor='black',markeredgecolor='black',linestyle='none'))
        text(fig,1209,y,label,size=17)
    save_csv('enrichment_display.csv',['ontology','term','neg_log10_p_adjust_display','count_display'],
             [(g,t,v,n) for g,t,v,n in zip(['BP']*5+['CC']*5+['MF']*5,GO_TERMS,values,counts)])
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_enrichment(fig)
    (letter, x, y) = ('B', 472, 0)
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
        fig.savefig(out / f"panel_B.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
