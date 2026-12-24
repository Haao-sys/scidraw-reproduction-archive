"""Editable GO dot plots reconstructed from the supplied reference aesthetic.

GeneRatio, adjusted p values, and dot diameters are visual estimates only.
The CSV tables document their status and are not original enrichment results.
"""
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np

from layout import BASE, PT, axes, panel, text


def _read(panel_name):
    with (BASE / 'source_data' / f'panel_{panel_name.lower()}_go.csv').open(
            encoding='utf-8', newline='') as handle:
        records = list(csv.DictReader(handle))
    for row in records:
        for key in ['row_index', 'column_index', 'gene_ratio',
                    'p_adjust', 'display_diameter_px']:
            row[key] = float(row[key])
    return records


def _dotplot(fig, name, box, terms, categories):
    rows = _read(name)
    ax = axes(fig, box, name=f'panel_{name}_go')
    ax.set_xlim(-.7, 4.75)
    ax.set_ylim(len(terms)-.25, -.85)
    ax.set_xticks(np.arange(len(categories)), labels=categories,
                  rotation=90, fontsize=19*PT)
    ax.set_yticks(np.arange(len(terms)), labels=terms, fontsize=18*PT)
    ax.set_xticks(np.arange(-.5, 4.6, .5), minor=True)
    ax.tick_params(axis='both', length=3*PT, width=.55,
                   pad=7*PT, which='major')
    ax.tick_params(axis='x', which='minor', length=0)
    ax.grid(which='major', color='#E9E9E9', linewidth=.28, zorder=0)
    ax.grid(which='minor', axis='x', color='#F3F3F3', linewidth=.24, zorder=0)
    for side in ax.spines.values():
        side.set_visible(True)
        side.set_linewidth(.35)
        side.set_color('#717171')
    ax.scatter([row['column_index'] for row in rows],
               [row['row_index'] for row in rows],
               s=[(row['display_diameter_px']*PT)**2 for row in rows],
               c=[row['p_adjust'] for row in rows],
               cmap='viridis', norm=mpl.colors.Normalize(.001, .05),
               edgecolors='#2E2E2E', linewidths=.35, zorder=3)
    return ax


def _legends(fig, x, y, diameters, ratio_ys, color_y):
    text(fig, x, y, 'GeneRatio', 19)
    ratio_ax = axes(fig, [x, ratio_ys[0]-18, 89,
                         ratio_ys[-1]-ratio_ys[0]+36],
                    name=f'go_size_legend_{x}')
    ratio_ax.set_xlim(x, x+89)
    ratio_ax.set_ylim(ratio_ys[-1]+18, ratio_ys[0]-18)
    ratio_ax.axis('off')
    for ratio, cy, diameter in zip([.25, .5, .75, 1.], ratio_ys, diameters):
        ratio_ax.scatter([x+20], [cy], s=(diameter*PT)**2,
                         color='black', linewidths=.3, zorder=3)
        text(fig, x+49, cy, f'{ratio:.2f}', 19)
    text(fig, x, color_y-23, 'p.adjust', 19)
    color_ax = axes(fig, [x+6, color_y, 30, 66],
                    name=f'go_colour_legend_{x}')
    gradient = np.linspace(.001, .05, 256).reshape(-1, 1)
    color_ax.imshow(gradient, cmap='viridis', origin='lower',
                    vmin=.001, vmax=.05, aspect='auto',
                    extent=[0, 1, .001, .05], interpolation='bilinear')
    color_ax.axis('off')
    text(fig, x+44, color_y+3, '0.05', 19)
    text(fig, x+44, color_y+66, '1E-3', 19)


def draw_panel_c(fig):
    text(fig, 404, 603, 'GO:BP MYT1L-activated genes (P1)',
         24, ha='center')
    terms = [
        'cell–cell adhesion via plasma membrane',
        'synaptic transmission, glutamatergic',
        'cell–cell junction assembly',
        'glutamate receptor signaling pathway',
        'negative regulation of stress fiber assembly',
        'Golgi to plasma membrane transport',
        'protein localization to synapse',
    ]
    categories = ['D1 InhN', 'D2 InhN', 'L2–4 ExN_3', 'L5 ExN', 'Sst InhN']
    ax = _dotplot(fig, 'C', [370, 640, 234, 258], terms, categories)
    # Preserve the large row spacing and the reference's shallow top margin.
    ax.set_ylim(6.75, -.85)
    _legends(fig, 628, 650, [22, 27, 30, 33],
             [681, 712, 748, 785], 855)
    return ax


def draw_panel_d(fig):
    text(fig, 1289, 603, 'GO:BP MYT1L-repressed genes (P1)',
         24, ha='center')
    terms = [
        'negative regulation of endocytosis',
        'regulation of response to oxidative stress',
        'axon guidance',
        'neuron projection guidance',
        'axonogenesis',
        'negative regulation of dendrite development',
        'positive regulation of axonogenesis',
        'positive regulation of nervous system development',
        'positive regulation of glycolytic process',
        'positive regulation of interferon-beta production',
        'negative regulation of trans-synaptic signaling',
        'synaptic transmission, glutamatergic',
        'retrograde trans-synaptic signaling',
        'presynaptic modulation of chemical synaptic transmission',
    ]
    categories = ['D1 InhN', 'Im L2–4 ExN', 'L5 ExN', 'L6 ExN', 'Sst InhN']
    ax = _dotplot(fig, 'D', [1281, 631, 211, 339], terms, categories)
    ax.set_xlim(-.65, 4.75)
    ax.set_ylim(13.9, -1.)
    _legends(fig, 1513, 646, [16, 20, 23, 26],
             [678, 704, 732, 764], 859)
    return ax


if __name__ == '__main__':
    import matplotlib.pyplot as plt
    from layout import WIDTH_MM, HEIGHT_MM, style
    style()
    figure = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_c(figure)
    draw_panel_d(figure)
    qa = BASE / 'qa'
    qa.mkdir(exist_ok=True)
    figure.savefig(qa / 'go_panels_full.png', dpi=278,
                   facecolor='white')
    from PIL import Image
    im = Image.open(qa / 'go_panels_full.png')
    sx, sy = im.width/1632, im.height/1535
    im.crop((0, int(568*sy), im.width, int(1090*sy))).save(
        qa / 'go_panels_preview.png')
