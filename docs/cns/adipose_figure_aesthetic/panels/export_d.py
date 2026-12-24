"""Panel d · 不同脂肪部位的细胞比例
队列和网络使用演示数值。 仅供版式参考。
修改位置见 按细胞类型和组织部位分组的样本比例。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_d.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (STYLE, Text, configure_style, np, plot_bar_samples, proportion_axis, section_title)


# Fig1.py · L120–144
def draw_panel_d(fig):
    ax = proportion_axis(fig, [.805, .320, .187, .271], 'WAT depots')
    rows = [
        ('adipocytes', 'sc', .8, 15, 10, 7, '#ead2ed'),
        ('adipocytes', 'om', 1.55, 25, 12, 4, '#c7b1cc'),
        ('adipocytes', 'pv', 2.30, 35, 0, 1, '#9b7ba1'),
        ('immune', 'sc', 4.00, 25, 16, 9, '#d6e6f2'),
        ('immune', 'om', 4.75, 21, 4, 6, '#b4cfe1'),
        ('immune', 'pv', 5.50, 13, 0, 1, '#94b9cd'),
        ('vascular', 'sc', 7.20, 16, 8, 9, '#c4f4d0'),
        ('vascular', 'om', 7.95, 8, 3, 5, '#68b68d'),
        ('vascular', 'pv', 8.70, 18, 0, 1, '#3e9969'),
        ('FAPs', 'sc', 10.30, 37, 17, 9, '#f4e65c'),
        ('FAPs', 'om', 11.05, 50, 8, 5, '#eda935'),
        ('FAPs', 'pv', 11.80, 34, 0, 1, '#ed8c2f'),
    ]
    data = plot_bar_samples(ax, rows, np.random.default_rng(45),
                            {('immune', 'sc'): 56, ('vascular', 'sc'): 48,
                             ('FAPs', 'sc'): 80})
    ax.set_ylim(12.2, 0)
    ax.set_yticks([r[2] for r in rows], [r[1] for r in rows])
    for y, label in [(0, 'adipocytes'), (3.05, 'immune'),
                     (6.40, 'vascular'), (9.50, 'FAPs')]:
        section_title(ax, y, label)
    return [ax], data

def build_panel():
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    draw_panel_d(fig)
    (label, x, y) = ('d', 0.766, 0.623)
    fig.text(x, y, label, fontsize=23.5, ha='left', va='top', fontweight='normal')
    for text in fig.findobj(Text):
        text.set_fontsize(text.get_fontsize() * STYLE['typography_scale'])
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_d.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
