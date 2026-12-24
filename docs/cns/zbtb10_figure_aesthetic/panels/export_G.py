"""Panel G · 过表达组报告基因活性
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 REPLICATES 中 G 组的重复值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_G.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_validation import (LAVENDER, MINT, PURPLE, REPLICATES, TEAL, _bar_points, _bracket, axes, legend, simple_axis)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_validation.py · L66–122
def draw_validation(fig):
    # G — matching slim plot with room above the bars for the long bracket.
    ax = axes(fig, 937, 1020, 167, 332, name='G_reporter')
    simple_axis(ax)
    ax.set_xlim(0,167)
    ax.set_ylim(0,1.5)
    ax.set_yticks([0,.5,1,1.5])
    ax.set_yticklabels(['0.0','0.5','1.0','1.5'])
    ax.set_xticks([45,117], ['', ''])
    ax.set_ylabel('Relative luciferase activity', fontweight='bold', labelpad=0)
    _bar_points(ax,45,REPLICATES[4][3],MINT,TEAL,width=44,spread=14)
    _bar_points(ax,117,REPLICATES[5][3],LAVENDER,PURPLE,width=44,spread=14)
    _bracket(ax,45,117,1.20,1.105,.405,'<0.0001',1.285,fontsize=23)
    legend(fig, 967, 1012, [('Vector',TEAL),('OE-ZBTB10',PURPLE)],
           size=22,dy=26,marker_px=16)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_validation(fig)
    (letter, x, y) = ('G', 850, 985)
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
        fig.savefig(out / f"panel_G.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
