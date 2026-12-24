"""Panel E · GPX4 位点与结合信号
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 基因坐标、信号和转录本模型。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_E.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_overlap_track import (PT, PURPLE, Rectangle, TEAL, _save_display_data, axes, np)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_overlap_track.py · L33–117
def draw_overlap_track(fig):
    track = axes(fig, 821, 772, 534, 170, name='E_genome_track')
    track.set_xlim(821, 1355)
    track.set_ylim(942, 772)
    track.set_xticks([])
    track.set_yticks([])
    for spine in track.spines.values():
        spine.set_visible(True)
        spine.set_edgecolor(PURPLE)
        spine.set_linewidth(.9)

    left, right = 824.0, 1351.0
    start, stop = 1101350, 1107000
    coords = np.linspace(start, stop, 600)
    xx = np.linspace(left, right, len(coords))
    def gaussian(center, width, height):
        return height * np.exp(-.5 * ((xx - center) / width)**2)
    signal = (gaussian(924, 46, 58) + gaussian(1068, 76, 22)
              + gaussian(1103, 19, 7) + gaussian(1148, 25, 4)
              + 3.5 + 1.1 * np.sin(xx / 18)
              + .45 * np.sin(xx / 5.8) + .18 * np.cos(xx * 2.1))
    baseline = 879
    track.fill_between(xx, baseline, baseline-signal, color=TEAL, linewidth=0)
    track.plot([left, right], [baseline, baseline], color=TEAL, lw=.4)
    track.text(1184, 837, 'ZBTB10', color='#AFCFC9', fontsize=23*PT,
               fontweight='bold', va='center')

    ruler_y = 790
    track.plot([left, right], [ruler_y, ruler_y], color='#555555', lw=.65)
    def x_for_coordinate(value):
        return left + (value-start)/(stop-start)*(right-left)
    for value in range(1101400, 1107001, 100):
        is_major = value % 1000 == 0
        xx_tick = x_for_coordinate(value)
        track.plot([xx_tick, xx_tick], [ruler_y, ruler_y-(11 if is_major else 5)],
                   color='#555555', lw=.45)
        if is_major and value < 1107000:
            track.text(xx_tick, 800, str(value), color='#444444',
                       fontsize=12.8*PT, ha='center', va='center')
    track.text(1333, 780, 'p13.3', color='#333333', fontsize=11*PT,
               ha='right', va='center')
    track.plot([left, right], [812, 812], color='#B5B5B5', lw=.35)

    transcript_rows = [888, 904, 919, 934]
    transcript_starts = [1074, 1074, 1080, 1140]
    for row, first in zip(transcript_rows, transcript_starts):
        last = 1332
        track.plot([first, last], [row, row], color=PURPLE, lw=.8)
        for arrow_x in np.arange(first+15, last-8, 19):
            track.plot([arrow_x-3, arrow_x, arrow_x-3],
                       [row-3, row, row+3], color=PURPLE, lw=.65)
        exon_spans = [(first, first+17), (1183, 1191), (1200, 1212),
                      (1229, 1244), (1283, 1286), (1297, 1301),
                      (1306, 1311), (1317, 1331)]
        if row == 934:
            exon_spans = [(1140, 1160), (1183, 1191), (1200, 1212),
                          (1229, 1244), (1283, 1286), (1297, 1301),
                          (1306, 1311), (1317, 1331)]
        for exon_left, exon_right in exon_spans:
            track.add_patch(Rectangle((exon_left, row-4.4), exon_right-exon_left,
                                      8.8, facecolor=PURPLE, edgecolor='none'))
        track.text(first-5, row, 'GPX4', ha='right', va='center', color=PURPLE,
                   fontsize=14.8*PT)
    _save_display_data(coords, signal)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_overlap_track(fig)
    (letter, x, y) = ('E', 786, 743)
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
        fig.savefig(out / f"panel_E.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
