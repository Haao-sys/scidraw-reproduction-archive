"""Editable four-panel heatmap aesthetic reconstructed from a reference image.

Default values are image-derived estimates, not experimental measurements.
Default dendrograms trace the reference geometry; they are not new clustering.
Importing this module does not draw, export, or open any application.
"""
from pathlib import Path
import csv
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


BASE = Path(__file__).resolve().parent
PANEL_IDS = ['down_inter_low', 'down_high_inter',
             'up_inter_low', 'up_high_inter']
CELL_TYPES = ['Exc', 'Inh', 'Astro', 'Oligo', 'OPC', 'Mic', 'Vasc']


def load_inputs():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8-sig'))
    source = BASE / style['data_file']
    with source.open(encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle))
    panels = {}
    for panel_id in PANEL_IDS:
        selected = [row for row in rows if row['panel'] == panel_id]
        selected.sort(key=lambda row: int(row['row_id'].rsplit('_', 1)[-1]))
        if not selected:
            raise ValueError(f'No rows for {panel_id}')
        row_ids = [row['row_id'] for row in selected]
        if len(set(row_ids)) != len(row_ids):
            raise ValueError(f'Duplicate row_id in {panel_id}')
        matrix = np.array([[float(row[cell]) for cell in CELL_TYPES]
                           for row in selected])
        if not np.all(np.isfinite(matrix)):
            raise ValueError(f'Missing or non-finite values in {panel_id}')
        panels[panel_id] = {
            'values': matrix,
            'genes': [row['gene'] for row in selected],
            'row_ids': row_ids,
        }
    palette = json.loads((BASE / style['palette_file']).read_text(encoding='utf-8-sig'))
    if style['row_mode'] == 'reference':
        traces = json.loads((BASE / style['tree_file']).read_text(encoding='utf-8-sig'))
        if any(len(panels[panel]['genes']) != 18 for panel in PANEL_IDS):
            raise ValueError('Reference tree geometry requires 18 rows per panel; '
                             'use row_mode="cluster" with other row counts.')
    elif style['row_mode'] == 'cluster':
        traces = None
    else:
        raise ValueError('row_mode must be reference or cluster')
    return style, panels, palette, traces


def configure_style(style):
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': [style['font_family'], 'Helvetica', 'DejaVu Sans'],
        'font.size': style['font_size_pt'],
        'font.weight': 'normal',
        'text.color': '#111111',
        'figure.facecolor': 'white',
        'axes.facecolor': 'white',
        'savefig.facecolor': 'white',
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'mathtext.fontset': 'custom',
        'mathtext.rm': style['font_family'],
        'mathtext.it': style['font_family'] + ':italic',
        'mathtext.bf': style['font_family'] + ':bold',
        'axes.unicode_minus': False,
        'xtick.major.size': 0,
        'ytick.major.size': 0,
        'legend.frameon': False,
        'path.simplify': False,
    })


def reference_rect(style, x, y, width, height):
    cw, ch = style['reference_canvas']
    return [x / cw, 1 - (y + height) / ch, width / cw, height / ch]


def text_at(fig, style, x, y, label, **kwargs):
    cw, ch = style['reference_canvas']
    return fig.text(x / cw, 1 - y / ch, label, **kwargs)


def make_cmap(palette, style):
    positions = (np.asarray(palette['values'], dtype=float) - style['vmin'])
    positions /= style['vmax'] - style['vmin']
    if positions[0] != 0 or positions[-1] != 1 or np.any(np.diff(positions) <= 0):
        raise ValueError('Palette anchors must cover vmin to vmax monotonically')
    return LinearSegmentedColormap.from_list(
        'reference_blue_purple_white_coral',
        list(zip(positions.tolist(), palette['colors'])), N=1024)


def draw_reference_tree(fig, style, panel_id, traces):
    tree = traces.get('panels', traces)[panel_id]
    left, top, width, height = tree['roi']
    ax = fig.add_axes(reference_rect(style, left, top, width, height),
                      label=f'tree_{panel_id}')
    segments = np.asarray(tree['segments'], dtype=float).reshape(-1, 2, 2)
    system = tree.get('coordinate_system',
                      traces.get('coordinate_system', 'source_pixels_top_left'))
    if system == 'source_pixels_top_left':
        segments -= [left, top]
    elif system != 'roi_local_top_left':
        raise ValueError(f'Unsupported trace coordinates: {system}')
    ax.add_collection(LineCollection(
        segments, colors=style['line_color'],
        linewidths=style['tree_width_pt'], capstyle='butt', joinstyle='miter'))
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.set_axis_off()
    return ax


def draw_computed_tree(fig, style, panel_id, panel, matrix_left):
    """For real replacement values: average linkage, Euclidean distance.

    Clustering is opt-in and does not run for image-estimate reproduction.
    """
    from scipy.cluster.hierarchy import linkage, dendrogram
    if len(panel['genes']) < 2:
        raise ValueError('Clustering needs at least two rows per panel')
    z = linkage(panel['values'], method='average', metric='euclidean',
                optimal_ordering=True)
    tree = dendrogram(z, no_plot=True)
    left, width = matrix_left - 52, 49
    ax = fig.add_axes(reference_rect(style, left, style['matrix_top'],
                                   width, style['matrix_height']),
                      label=f'tree_{panel_id}')
    n = len(panel['genes'])
    segments = [np.column_stack([d, i])
                for d, i in zip(tree['dcoord'], tree['icoord'])]
    ax.add_collection(LineCollection(segments, colors=style['line_color'],
                                     linewidths=style['tree_width_pt']))
    ax.set_xlim(max(z[:, 2]) * 1.06 if max(z[:, 2]) else 1.0, 0)
    ax.set_ylim(n * 10, 0)
    ax.set_axis_off()
    order = tree['leaves']
    return {'values': panel['values'][order],
            'genes': [panel['genes'][idx] for idx in order],
            'row_ids': [panel['row_ids'][idx] for idx in order]}


def draw_heatmap(fig, style, panel_id, panel, left, cmap, norm):
    matrix = panel['values']
    nrows, ncols = matrix.shape
    top, width, height = (style['matrix_top'], style['matrix_width'],
                          style['matrix_height'])
    ax = fig.add_axes(reference_rect(style, left, top, width, height),
                      label=f'heatmap_{panel_id}')
    ax.pcolormesh(np.arange(ncols + 1), np.arange(nrows + 1), matrix,
                  cmap=cmap, norm=norm, shading='flat',
                  edgecolors=style['line_color'],
                  linewidth=style['grid_width_pt'],
                  antialiased=True, rasterized=False)
    ax.set_xlim(0, ncols)
    ax.set_ylim(nrows, 0)
    ax.set_yticks([])
    ax.set_xticks(np.arange(ncols) + .5, CELL_TYPES,
                  rotation=90, ha='center', va='top',
                  fontsize=style['cell_size_pt'])
    ax.tick_params(axis='x', pad=1.3, length=0)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(style['line_color'])
        spine.set_linewidth(style['frame_width_pt'])
    for row, gene in enumerate(panel['genes']):
        text_at(fig, style, left + width + style['gene_label_gap'],
                top + (row + .5) * height / nrows, gene,
                ha='left', va='center', fontstyle='italic',
                fontsize=style['gene_size_pt'],
                gid=f'gene_{panel_id}_{panel["row_ids"][row]}')
    return ax


def build_figure():
    style, panels, palette, traces = load_inputs()
    configure_style(style)
    fig = plt.figure(figsize=(style['width_mm'] / 25.4,
                              style['height_mm'] / 25.4))
    cmap = make_cmap(palette, style)
    norm = Normalize(vmin=style['vmin'], vmax=style['vmax'], clip=True)
    text_at(fig, style, 9, 13, 'B', fontsize=style['panel_size_pt'],
            ha='left', va='top', gid='panel_label')
    for label, x1, x2 in [('Downregulated', 85, 597),
                           ('Upregulated', 748, 1262)]:
        text_at(fig, style, (x1 + x2) / 2, 40.5, label,
                fontsize=style['group_size_pt'], ha='center', va='center',
                gid=f'group_{label.lower()}')
        cw, ch = style['reference_canvas']
        fig.add_artist(Line2D([x1 / cw, x2 / cw], [1 - 64 / ch] * 2,
                              transform=fig.transFigure,
                              linewidth=style['header_width_pt'],
                              color=style['line_color']))
    for index, panel_id in enumerate(PANEL_IDS):
        left = style['matrix_lefts'][index]
        subtitle = 'Inter vs Low' if index % 2 == 0 else 'High vs Inter'
        text_at(fig, style, left + style['matrix_width'] / 2, 91, subtitle,
                fontsize=style['comparison_size_pt'], ha='center', va='center',
                gid=f'comparison_{panel_id}')
        panel = panels[panel_id]
        if style['row_mode'] == 'reference':
            draw_reference_tree(fig, style, panel_id, traces)
        else:
            panel = draw_computed_tree(fig, style, panel_id, panel, left)
        draw_heatmap(fig, style, panel_id, panel, left, cmap, norm)
    x, y, width, height = style['colorbar_rect']
    cax = fig.add_axes(reference_rect(style, x, y, width, height),
                       label='shared_log2fc_colorbar')
    edges = np.linspace(style['vmin'], style['vmax'], 257)
    centers = .5 * (edges[:-1] + edges[1:])
    cax.pcolormesh([0, 1], edges, centers[:, None], cmap=cmap, norm=norm,
                   shading='flat', linewidth=0, edgecolor='face',
                   rasterized=False)
    cax.set_xlim(0, 1)
    cax.set_ylim(style['vmin'], style['vmax'])
    cax.set_xticks([])
    cax.set_yticks(np.arange(-3, 4))
    cax.yaxis.tick_right()
    cax.tick_params(axis='y', pad=2.0, length=0,
                    labelsize=style['font_size_pt'])
    for spine in cax.spines.values():
        spine.set_visible(False)
    text_at(fig, style, x, y - 24, r'$\mathrm{log}_{2}\mathrm{FC}$', ha='left', va='center',
            fontsize=style['font_size_pt'], gid='scale_title')
    if style.get('show_approximation_note', True):
        text_at(fig, style, 1417, 603,
                'Aesthetic reconstruction\nImage-derived values',
                ha='right', va='bottom', fontsize=4.6,
                color='#696969', linespacing=1.3, gid='data_identity')
    return fig


def main():
    fig = build_figure()
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8-sig'))
    old_cwd = Path.cwd()
    try:
        os.chdir(BASE)
        fig.savefig('Fig1.pdf')
        fig.savefig('Fig1.svg')
        fig.savefig('Fig1.png', dpi=style['export_dpi'])
        fig.savefig('Fig1.tiff', dpi=style['export_dpi'],
                    pil_kwargs={'compression': 'tiff_lzw'})
        fig.savefig('Fig1_preview.png', dpi=style['preview_dpi'])
    finally:
        os.chdir(old_cwd)
        plt.close(fig)


if __name__ == '__main__':
    main()
