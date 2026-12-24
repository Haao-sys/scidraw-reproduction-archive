"""Panel B2 · 下调基因 · High vs Inter
原图 B 的四个矩阵按从左到右编号，分图共用原色标。色格为图像估值。 仅供版式参考。
修改位置见 down_high_inter 矩阵、行树与 log₂FC 色标。source_data/image_estimates.csv、source_data/palette.json、source_data/dendrogram_traces.json。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_B2.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (CELL_TYPES, LineCollection, Normalize, PANEL_IDS, configure_style, load_inputs, make_cmap, np, reference_rect, text_at)


# Fig1.py · L158–187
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

# Fig1.py · L108–126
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

# Fig1.py · L129–155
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

def build_panel():
    style, panels, palette, traces = load_inputs()
    configure_style(style)
    fig = plt.figure(figsize=(style['width_mm'] / 25.4,
                              style['height_mm'] / 25.4))
    cmap = make_cmap(palette, style)
    norm = Normalize(vmin=style['vmin'], vmax=style['vmax'], clip=True)
    index = 1
    panel_id = PANEL_IDS[index]
    left = style['matrix_lefts'][index]
    text_at(fig, style, left-76, 13, 'B2', fontsize=style['panel_size_pt']*.7, ha='left', va='top')
    text_at(fig, style, left+90, 40, 'Downregulated', fontsize=style['group_size_pt'], ha='center', va='center')
    text_at(fig, style, left+90, 91, 'High vs Inter', fontsize=style['comparison_size_pt'], ha='center', va='center')
    panel = panels[panel_id]
    if style['row_mode'] == 'reference':
        draw_reference_tree(fig, style, panel_id, traces)
    else:
        panel = draw_computed_tree(fig, style, panel_id, panel, left)
    draw_heatmap(fig, style, panel_id, panel, left, cmap, norm)
    x, y, width, height = style['colorbar_rect']
    x = left + 305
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
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_B2.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
