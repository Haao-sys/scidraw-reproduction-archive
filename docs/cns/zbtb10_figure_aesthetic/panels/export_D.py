"""Panel D · FerrDb、CUT&Tag 与 RNA-seq
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 三组基因的区域计数与交集标签。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_D.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_overlap_track import (Circle, PURPLE, TEAL, axes, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_overlap_track.py · L33–117
def draw_overlap_track(fig):
    overlap = axes(fig, 492, 718, 306, 268, name='D_overlap', off=True)
    overlap.set_xlim(492, 798)
    overlap.set_ylim(986, 718)
    overlap.set_aspect('equal')
    for center, radius, color, alpha in [
        ((632, 809), 86, PURPLE, .30),
        ((589, 894), 85, TEAL, .30),
        ((675, 894), 85, '#45B7A7', .40),
    ]:
        overlap.add_patch(Circle(center, radius, facecolor=color,
                                 edgecolor='none', alpha=alpha))
    for x, y, label in [(632, 778, '196'), (577, 839, '85'),
                        (679, 839, '117'), (545, 913, '3065'),
                        (633, 924, '2388'), (719, 913, '7234'),
                        (632, 865, 'GPX4')]:
        text(fig, x, y, label, size=23, ha='center')
    text(fig, 632, 746, 'FerrDb', size=23, ha='center', color=PURPLE)
    text(fig, 547, 954, 'CUT&Tag', size=23, ha='center', color=TEAL)
    text(fig, 741, 954, 'RNA Seq Down', size=23, ha='center', color='#00A58F')

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_overlap_track(fig)
    (letter, x, y) = ('D', 496, 717)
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
        fig.savefig(out / f"panel_D.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
