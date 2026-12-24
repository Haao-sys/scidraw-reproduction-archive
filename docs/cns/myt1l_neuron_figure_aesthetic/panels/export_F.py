"""Panel F · 不同亚群的拟时序分布
曲线、点云和统计标注来自参考图估读，未重新做统计检验。 仅供版式参考。
修改位置见 各组上下须、四分位数与中位数。source_data/panel_f_box_estimates.csv。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_F.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_trajectory import (HET, PT, RED, Rectangle, SX, SY, WT, axes, original_box, read_rows, swatch, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_trajectory.py · L33–71
def draw_panel_f(fig):
    """Paired horizontal quartile boxes, preserving reference order and scale."""
    text(fig, 957, 1093, 'Excitatory neuron trajectory', 23.5, ha='center')
    ax = axes(fig, original_box(1042, 1374, 343, 443), 'F_pseudotime')
    rows = read_rows('panel_f_box_estimates.csv')
    groups = list(dict.fromkeys(row['cell_type'] for row in rows))
    for row in rows:
        group = int(row['row'])
        offset = -.20356 if row['condition'] == 'WT' else .20356
        y = group + offset
        lo, q1, med, q3, hi = [float(row[key]) for key in
                              ('whisker_low', 'q1', 'median', 'q3', 'whisker_high')]
        color = WT if row['condition'] == 'WT' else HET
        ax.plot([lo, hi], [y, y], color='#555555', linewidth=.38, zorder=1)
        ax.add_patch(Rectangle((q1, y - .1934), q3 - q1, .3868,
                              facecolor=color, edgecolor='#424242',
                              linewidth=.45, zorder=2))
        ax.plot([med, med], [y - .1934, y + .1934],
                color='#414141', linewidth=.68, zorder=3)
    ax.set_xlim(-1.5, 30.26)
    ax.set_ylim(8.604, -.417)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_yticks(range(len(groups)), groups)
    ax.tick_params(axis='both', labelsize=21 * PT, width=.55, length=2.1)
    ax.tick_params(axis='y', pad=3.2)
    text(fig, (1042 + 343 / 2) * SX, 1522.5, 'Pseudotime', 23.5,
         ha='center')

    # Original stars are annotations, not inferred from image-estimated boxes.
    for px, py in [(1090, 1398), (1210, 1447), (1188, 1496),
                   (1225, 1545), (1250, 1594)]:
        text(fig, px * SX, py * SY, '*', 29, color=RED,
             fontweight='bold', ha='center', va='center')
    swatch(fig, 1048, 1153, WT, 'WT', 21, 14)
    swatch(fig, 1048, 1173, HET, 'Het', 21, 14)
    text(fig, 1104, 1130, 'p<0.05', 21)
    text(fig, 1101, 1163, ']', 24)
    text(fig, 1115, 1165, '*', 29, color=RED, fontweight='bold')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_f(fig)
    (letter, x, y) = ('F', 645, 1050)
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
        fig.savefig(out / f"panel_F.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
