"""Panel H · 敲低组报告基因活性
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 REPLICATES 中 H 组的重复值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_H.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_validation import (LAVENDER, MINT, ORANGE, PURPLE, REPLICATES, TEAL, _bar_points, _bracket, _marker_legend, axes, simple_axis)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_validation.py · L66–122
def draw_validation(fig):
    # H — three perturbation groups; sparse top legend reproduces the source.
    ax = axes(fig, 1173, 1020, 200, 332, name='H_reporter')
    simple_axis(ax)
    ax.set_xlim(0,200)
    ax.set_ylim(0,8)
    ax.set_yticks([0,2,4,6,8])
    ax.set_xticks([39,99,160], ['', '', ''])
    ax.set_ylabel('Relative luciferase activity',fontweight='bold',labelpad=0)
    _bar_points(ax,39,REPLICATES[6][3],MINT,TEAL,width=39,spread=12,marker_px=13)
    _bar_points(ax,99,REPLICATES[7][3],LAVENDER,PURPLE,width=39,spread=12,marker_px=13)
    _bar_points(ax,160,REPLICATES[8][3],'#F7DDB4',ORANGE,width=39,spread=12,marker_px=13)
    _bracket(ax,39,99,5.05,1.35,4.45,'<0.0001',5.60,fontsize=22)
    _bracket(ax,39,160,6.55,6.05,4.45,'<0.0001',7.10,fontsize=22)
    _marker_legend(fig,1196,991,'NC',TEAL,size=18)
    _marker_legend(fig,1253,991,'si#2',ORANGE,size=18)
    _marker_legend(fig,1196,1023,'si#1',PURPLE,size=18)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_validation(fig)
    (letter, x, y) = ('H', 1110, 985)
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
        fig.savefig(out / f"panel_H.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
