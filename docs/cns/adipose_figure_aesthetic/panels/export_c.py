"""Panel c · 不同测序方法的细胞比例
队列和网络使用演示数值。 仅供版式参考。
修改位置见 按细胞类型和测序方法分组的样本比例。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_c.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (STYLE, Text, configure_style, np, plot_bar_samples, proportion_axis, section_title)


# Fig1.py · L98–117
def draw_panel_c(fig):
    ax = proportion_axis(fig, [.543, .320, .188, .270], 'methods')
    rows = [
        ('adipocytes', 'snSeq', 1.25, 21, 9, 7, '#9b7ba1'),
        ('immune', 'scSeq', 3.90, 26, 11, 7, '#94b9cd'),
        ('immune', 'snSeq', 5.05, 22, 11, 7, '#d6e6f2'),
        ('vascular', 'scSeq', 7.10, 9, 4, 7, '#3e9969'),
        ('vascular', 'snSeq', 8.25, 20, 10, 7, '#9bdfb3'),
        ('FAPs', 'scSeq', 10.25, 45, 11, 7, '#ed8c2f'),
        ('FAPs', 'snSeq', 11.40, 35, 14, 7, '#f2bd45'),
    ]
    data = plot_bar_samples(ax, rows, np.random.default_rng(43),
                            {('immune', 'snSeq'): 56,
                             ('vascular', 'snSeq'): 47,
                             ('FAPs', 'snSeq'): 79})
    ax.set_yticks([r[2] for r in rows], [r[1] for r in rows])
    for y, label in [(0, 'adipocytes'), (2.75, 'immune'),
                     (6.00, 'vascular'), (9.10, 'FAPs')]:
        section_title(ax, y, label)
    return [ax], data

def build_panel():
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    draw_panel_c(fig)
    (label, x, y) = ('c', 0.482, 0.623)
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
        fig.savefig(out / f"panel_c.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
