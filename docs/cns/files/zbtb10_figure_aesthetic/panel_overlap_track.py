"""Editable overlap schematic and synthetic locus track for aesthetic study.

Displayed overlap numbers and labels transcribe the supplied reference image.
The genome signal is a deterministic visual example, not experimental data.
"""
import csv
import json
import numpy as np
from matplotlib.patches import Circle, Rectangle

from layout import BASE, PT, TEAL, PURPLE, INK, axes, text


def _save_display_data(coordinates, signal):
    data_dir = BASE / 'data'
    data_dir.mkdir(exist_ok=True)
    with (data_dir / 'genome_track_demo.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['coordinate_demo', 'signal_demo', 'provenance'])
        writer.writerows((int(p), round(float(s), 6), 'SYNTHETIC_STYLE_DEMO')
                         for p, s in zip(coordinates, signal))
    counts = {
        'provenance': 'REFERENCE_DISPLAY_TRANSCRIPTION_ONLY; not recovered source data',
        'FerrDb_only': 196, 'CUT_and_Tag_only': 3065,
        'RNA_Seq_Down_only': 7234, 'FerrDb_CUT_and_Tag': 85,
        'FerrDb_RNA_Seq_Down': 117, 'CUT_and_Tag_RNA_Seq_Down': 2388,
        'triple_overlap_display': 'GPX4',
    }
    (data_dir / 'overlap_display_counts.json').write_text(
        json.dumps(counts, ensure_ascii=False, indent=2), encoding='utf-8')


def draw_overlap_track(fig):
    """Draw reference-matched D and E; the parent supplies panel letters."""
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

