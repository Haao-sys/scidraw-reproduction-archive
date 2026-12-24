"""Reference-faithful editable reconstruction of pseudotime panels F and G.

All plotted quantities are image estimates for aesthetic reconstruction only.
The red asterisks reproduce reference annotations; no test is calculated here.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from layout import BASE, W, H, WIDTH_MM, HEIGHT_MM, PT, WT, HET, RED
from layout import axes, text, panel, swatch, style

DATA = BASE / 'source_data'
SX, SY = W / 2000, H / 1882


def original_box(x, y, width, height):
    """Map measured original-image pixels to the shared layout coordinates."""
    return (x * SX, y * SY, width * SX, height * SY)


def read_rows(filename):
    with (DATA / filename).open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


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


def _draw_curve(fig, filename, box, xlim, ylim, xticks, yticks, title, legend_y,
                x_label=False):
    rows = read_rows(filename)
    ax = axes(fig, original_box(*box), title)
    xs = [float(row['pseudotime']) for row in rows]
    ys = [float(row['percent_change']) for row in rows]
    ax.axhline(0, color='#BDBDBD', linewidth=.6, dashes=(6.2, 6.2), zorder=0)
    curve, = ax.plot(xs, ys, color=HET, linewidth=.64, solid_capstyle='round',
                     solid_joinstyle='round', zorder=2)
    curve.get_path().should_simplify = False
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    if title == 'Im ExN_1':
        ax.set_yticklabels(['-10', '', '0', '5'])
    ax.tick_params(axis='both', labelsize=22 * PT, width=.55, length=2.2, pad=1.6)
    ax.set_ylabel('%Change\nfrom WT', fontsize=22 * PT, labelpad=1.3,
                  linespacing=1.04)
    ax.set_title(title, fontsize=24 * PT, pad=4.0)
    if x_label:
        text(fig, (1655.5 + 217.5 / 2) * SX, 1522.5, 'Pseudotime', 23.5,
             ha='center')
    swatch(fig, 1472, legend_y, HET, 'Het', 22, 14)
    return ax


def draw_panel_g(fig):
    """Two digitized irregular trajectories with native editable linework."""
    top = _draw_curve(fig, 'panel_g_im_l2_4_curve.csv',
                      (1655.5, 1383, 217.5, 180),
                      ((1655.5 - 1665.5) / 10.8, (1873 - 1665.5) / 10.8),
                      ((1487.5 - 1563) / 6.6, (1487.5 - 1383) / 6.6),
                      [0, 5, 10, 15], [-10, 0, 10], 'Im L2-4 ExN', 1244)
    bottom = _draw_curve(fig, 'panel_g_im_exn1_curve.csv',
                         (1655.5, 1661, 217.5, 156),
                         ((1655.5 - 1651.25) / 10.15,
                          (1873 - 1651.25) / 10.15),
                         ((1717.5 - 1817) / 9.8, (1717.5 - 1661) / 9.8),
                         [5, 10, 15, 20], [-10, -5, 0, 5], 'Im ExN_1', 1374,
                         x_label=True)
    return top, bottom


def digitize_source_data():
    """Recreate the small display-data tables from measured source geometry."""
    from PIL import Image
    from skimage.morphology import skeletonize
    from scipy.ndimage import label as component_label
    import heapq
    source = np.asarray(Image.open(DATA / 'reference.png').convert('RGB'))
    labels = ['Im ExN_2', 'Im L2–4 ExN', 'L2–4 ExN_1', 'L2–4 ExN_2',
              'Im ExN_1', 'L2–4 ExN_3', 'Im L5–6 ExN_2', 'Claustrum',
              'Im L5–6 ExN_1']
    # Pixel x positions: lower whisker, first quartile, median, third quartile,
    # upper whisker. WT then Het; calibrated by 0 at x=1058 and 10 at x=1166.
    box_pixels = [
        [(1058,1058,1060,1063,1069), (1058,1058,1060,1062,1068)],
        [(1058,1094,1107.5,1126,1170), (1058,1097,1115,1133,1187)],
        [(1102,1128,1132.5,1156,1165), (1098,1126,1131,1150,1165)],
        [(1092,1127,1140.5,1158,1204), (1090,1123,1139,1156,1204)],
        [(1130,1161,1174.5,1189,1228), (1130,1156,1174,1185,1222)],
        [(1100,1167,1199.5,1219,1281), (1099,1161,1196,1216,1272)],
        [(1182,1229,1243.5,1262,1304), (1168,1228,1246,1269,1323)],
        [(1245,1257,1261,1266,1272), (1243,1258,1263,1271,1282)],
        [(1266,1312,1331.5,1345,1375), (1266,1311,1333.5,1345,1375)],
    ]
    keys = ['row', 'cell_type', 'condition', 'whisker_low', 'q1', 'median',
            'q3', 'whisker_high', 'provenance']
    with (DATA / 'panel_f_box_estimates.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for row, (label, pairs) in enumerate(zip(labels, box_pixels)):
            for condition, values in zip(['WT', 'Het'], pairs):
                record = dict(row=row, cell_type=label, condition=condition,
                              provenance='image-estimated; not original observations')
                record.update(zip(keys[3:8], [round((v - 1058) / 10.8, 4) for v in values]))
                writer.writerow(record)

    curves = [
        ('panel_g_im_l2_4_curve.csv', 1380, 1500, 1665.5, 10.8, 1487.5, 6.6),
        ('panel_g_im_exn1_curve.csv', 1715, 1805, 1651.25, 10.15, 1717.5, 9.8),
    ]
    for filename, ylo, yhi, x0, xunit, y0, yunit in curves:
        pixels = source[ylo:yhi, 1664:1866].astype(float)
        mask = ((pixels[:, :, 2] - pixels[:, :, 0] > 12) &
                (pixels[:, :, 1] > 115) & (pixels[:, :, 0] < 220))
        components, count = component_label(mask, structure=np.ones((3, 3)))
        counts = np.bincount(components.ravel()); counts[0] = 0
        skeleton = skeletonize(components == counts.argmax())
        coords = {tuple(x) for x in np.argwhere(skeleton)}
        start = min(coords, key=lambda p: (p[1], p[0]))
        stop = max(coords, key=lambda p: (p[1], p[0]))
        # Follow the eight-connected centreline. Retaining multiple y values
        # at one x preserves short vertical turns lost by column averaging.
        queue = [(0., start)]; distances = {start: 0.}; predecessors = {}
        while queue:
            distance, current = heapq.heappop(queue)
            if current == stop:
                break
            if distance != distances[current]:
                continue
            for dy in [-1, 0, 1]:
                for dx in [-1, 0, 1]:
                    neighbour = current[0] + dy, current[1] + dx
                    if neighbour not in coords or not (dx or dy):
                        continue
                    cost = distance + (2 ** .5 if dx and dy else 1.)
                    if cost < distances.get(neighbour, np.inf):
                        distances[neighbour] = cost
                        predecessors[neighbour] = current
                        heapq.heappush(queue, (cost, neighbour))
        centreline = [stop]
        while centreline[-1] != start:
            centreline.append(predecessors[centreline[-1]])
        centreline.reverse()
        # Keep tiny excursions branching from the main centreline: these are
        # the visible short jagged turns of the reference trace. Drawing each
        # spur out and back preserves its native vector appearance.
        backbone = set(centreline)
        visited = set(backbone)
        traced = []

        def visit_spur(point):
            visited.add(point)
            traced.append(point)
            for dy in [-1, 0, 1]:
                for dx in [-1, 0, 1]:
                    neighbour = point[0] + dy, point[1] + dx
                    if neighbour in coords and neighbour not in visited:
                        visit_spur(neighbour)
                        traced.append(point)

        for point in centreline:
            traced.append(point)
            for dy in [-1, 0, 1]:
                for dx in [-1, 0, 1]:
                    neighbour = point[0] + dy, point[1] + dx
                    if neighbour in coords and neighbour not in visited:
                        visit_spur(neighbour)
                        traced.append(point)
        centreline = traced
        with (DATA / filename).open('w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['pseudotime', 'percent_change', 'source_x_px', 'source_y_px'])
            for row_y, col_x in centreline:
                x, y = col_x + 1664, row_y + ylo
                writer.writerow([round((x - x0) / xunit, 5),
                                 round((y0 - y) / yunit, 5), x, round(y, 4)])

    metadata = {
        'purpose': 'Aesthetic reconstruction from the supplied raster reference.',
        'status': 'Display estimates only; these are not original biological data.',
        'panel_f': {
            'method': 'Manual image measurement of quartile boxes and whisker endpoints.',
            'x_calibration': {'zero_pixel': 1058, 'pixels_per_pseudotime': 10.8},
            'asterisks': 'Copied visual annotations; no statistical test was calculated.'},
        'panel_g': {
            'method': 'Chromatic mask skeletonization and eight-connected centreline tracing; no averaging or smoothing.',
            'upper': {'x0_px': 1665.5, 'px_per_x': 10.8, 'y0_px': 1487.5, 'px_per_percent': 6.6},
            'lower': {'x0_px': 1651.25, 'px_per_x': 10.15, 'y0_px': 1717.5, 'px_per_percent': 9.8}},
        'editing': 'All text, boxes, medians, whiskers, axes, legends and curves are native vector objects.'}
    (DATA / 'panel_fg_provenance.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')


if __name__ == '__main__':
    digitize_source_data()
    style()
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    draw_panel_f(fig)
    draw_panel_g(fig)
    qa = BASE / 'qa'
    qa.mkdir(exist_ok=True)
    fig.savefig(qa / 'panels_fg_full.png', dpi=2000 / (WIDTH_MM / 25.4))
    fig.savefig(qa / 'panels_fg.svg')
    plt.close(fig)
    from PIL import Image
    with Image.open(qa / 'panels_fg_full.png') as image:
        image.crop((775,1270,1980,1882)).save(qa / 'panels_fg_preview.png')
