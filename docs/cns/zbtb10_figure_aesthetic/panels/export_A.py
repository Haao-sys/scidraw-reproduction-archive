"""Panel A · 上下调基因与 GPX4 标记
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 volcano_data() 的倍数变化和显著性坐标。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_A.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_discovery import (INK, PT, PURPLE, TEAL, axes, np, save_csv, volcano_data)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_discovery.py · L70–97
def draw_volcano(fig):
    ax=axes(fig,89,44,355,356,'A_volcano')
    gray,neg,pos=volcano_data()
    for values,color in [(gray,'#AAAAAA'),(neg,PURPLE),(pos,TEAL)]:
        ax.scatter(values[:,0],values[:,1],s=(6.8*PT)**2,
                   c=color,edgecolors='none',alpha=.96,rasterized=True,zorder=2)
    ax.set_xlim(-9,9)
    ax.set_ylim(-2,27)
    ax.set_xticks(np.arange(-8,9,2))
    ax.set_yticks(np.arange(0,26,5))
    ax.spines[['top','right']].set_visible(True)
    ax.tick_params(direction='out',pad=2)
    ax.set_xlabel('log2(Fold change)',fontweight='bold',labelpad=4)
    ax.set_ylabel('-log10(Adjusted P value)',fontweight='bold',labelpad=3)
    for x in [-np.log2(1.5),np.log2(1.5)]:
        ax.axvline(x,color=INK,lw=.65,ls=(0,(3,2)),zorder=4)
    ax.axhline(-np.log10(.05),color=INK,lw=.65,ls=(0,(2,2)),zorder=4)
    ax.text(-8.58,25.9,'Downregulated\n1.5 FC: 1917',fontsize=20*PT,
            fontweight='bold',ha='left',va='top',linespacing=1.1)
    ax.text(8.58,25.9,'Upregulated\n1.5 FC: 1393',fontsize=20*PT,
            fontweight='bold',ha='right',va='top',linespacing=1.1)
    ax.text(-.47,10.85,'GPX4',fontsize=21*PT,fontweight='bold',zorder=6)
    ax.text(-.14,3.42,'FBXW4',fontsize=21*PT,fontweight='bold',zorder=6)
    rows=[]
    for name,values in [('nonsignificant_demo',gray),('down_demo',neg),('up_demo',pos)]:
        rows.extend((name,float(x),float(y)) for x,y in values)
    save_csv('volcano_demo.csv',['display_group','log2FC','neg_log10_adjusted_p_demo'],rows)
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_volcano(fig)
    (letter, x, y) = ('A', 2, 0)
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
        fig.savefig(out / f"panel_A.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
