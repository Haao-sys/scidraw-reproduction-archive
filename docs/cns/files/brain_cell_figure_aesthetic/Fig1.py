"""Four-panel, reference-inspired single-cell figure with demonstration data.

All data inputs are local and replaceable. Dense embedding scatters are
rasterized; labels, legends, dot plots, frames and bars remain vector artwork.
Importing this module never exports files or opens a desktop application.
"""
from pathlib import Path
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.interpolate import splprep, splev
import numpy as np

BASE = Path(__file__).resolve().parent
CANVAS_W, CANVAS_H = 1440.0, 970.0


def rect(x, y, width, height):
    """Reference-layout units, measured from the top-left of the canvas."""
    return [x / CANVAS_W, 1 - (y + height) / CANVAS_H,
            width / CANVAS_W, height / CANVAS_H]


def figure_text(fig, x, y, text, **kwargs):
    return fig.text(x / CANVAS_W, 1 - y / CANVAS_H, text, **kwargs)


def configure_style(style):
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': [style['font_family'], 'Helvetica', 'DejaVu Sans'],
        'font.size': style['font_size'],
        'axes.linewidth': style['line_width'],
        'axes.facecolor': 'white',
        'figure.facecolor': 'white',
        'savefig.facecolor': 'white',
        'text.color': '#111111',
        'axes.edgecolor': '#3D3D3D',
        'axes.labelcolor': '#111111',
        'xtick.color': '#111111',
        'ytick.color': '#111111',
        'xtick.major.width': 0.45,
        'ytick.major.width': 0.45,
        'xtick.major.size': 2.0,
        'ytick.major.size': 2.0,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'legend.frameon': False,
    })


def load_embedding(base):
    path = base / 'source_data' / 'embedding_demo.npz'
    if not path.exists():
        raise FileNotFoundError('Missing source_data/embedding_demo.npz; '
                                'keep the supplied data file beside this script.')
    with np.load(path, allow_pickle=False) as stored:
        data = {key: stored[key].copy() for key in stored.files}
    required = {'xy', 'cell_type', 'expression', 'cell_types', 'genes', 'vmax'}
    if not required.issubset(data):
        raise ValueError(f'Embedding file is missing keys: {required - data.keys()}')
    xy, types, expr = data['xy'], data['cell_type'], data['expression']
    if xy.shape != (len(types), 2) or expr.shape != (len(types), len(data['genes'])):
        raise ValueError('xy, cell_type and expression dimensions do not agree.')
    if len(data['genes']) != 6 or len(data['cell_types']) != 7:
        raise ValueError('This template expects six features and seven cell types.')
    if not np.all(np.isfinite(xy)) or not np.all(np.isfinite(expr)):
        raise ValueError('Embedding coordinates and expression must be finite.')
    if len(data['vmax']) != 6 or np.any(data['vmax'] <= 0) or np.any(expr < 0):
        raise ValueError('vmax must be positive; expression must be nonnegative.')
    if np.any(types < 0) or np.any(types >= len(data['cell_types'])):
        raise ValueError('cell_type indexes must refer to cell_types.')
    return data


def embedding_axis(fig, box, xlim, ylim):
    ax = fig.add_axes(rect(*box))
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_axis_off()
    return ax


def draw_panel_a(fig, style, data):
    xy, types = data['xy'], data['cell_type']
    ax = embedding_axis(fig, (12, 20, 450, 420), (12, 462), (440, 20))
    ax.set_label('A | cell-type embedding')
    for idx, name in enumerate(data['cell_types']):
        selected = types == idx
        points = ax.scatter(xy[selected, 0], xy[selected, 1],
                            color=style['palette'][str(name)],
                            s=style['scatter_size'], linewidths=0,
                            marker='o', rasterized=True, zorder=2)
        points.set_gid('embedding_' + str(name))

    # A visual guide around the neuron islands; it carries no statistical meaning.
    contour = np.array([
        [204,177],[229,164],[243,143],[263,135],[272,111],[293,108],
        [312,124],[326,142],[348,145],[365,174],[382,213],[400,251],
        [420,268],[449,282],[460,302],[445,329],[421,345],[407,377],
        [376,401],[340,420],[299,434],[257,438],[227,433],[214,417],
        [207,389],[204,355],[204,317],[193,288],[182,259],[179,235],
        [186,209],[196,190],[204,177],
    ], dtype=float)
    knots, _ = splprep(contour.T, s=18, per=True)
    outline = np.array(splev(np.linspace(0, 1, 360), knots))
    ax.plot(outline[0], outline[1], color='#2E2E2E', lw=.48,
            linestyle=(0, (4.5, 4.8)), zorder=3)

    def direct_label(text, point, label_at, ha='left'):
        ax.annotate(text, xy=point, xytext=label_at, fontsize=7.4,
                    ha=ha, va='center', zorder=5,
                    arrowprops={'arrowstyle': '-', 'lw': .48,
                                'color': '#222222', 'shrinkA': 2, 'shrinkB': 1})

    direct_label('Astrocyte', (169,56), (81,37))
    direct_label('Vascular', (92,111), (67,77))
    direct_label('Microglia', (111,176), (44,191))
    direct_label('OPC', (366,89), (365,67))
    direct_label('Neuron', (387,202), (386,179))
    direct_label('Oligodendrocyte', (139,367), (75,388))
    ax.text(210,195,'Inhibitory',fontsize=7.2,ha='left',va='center',zorder=5)
    ax.text(299,282,'Excitatory',fontsize=7.2,ha='left',va='center',zorder=5)

    arrow_kwargs = dict(arrowstyle='-|>', mutation_scale=8.2,
                        color='#111111', lw=.9, shrinkA=0, shrinkB=0)
    ax.annotate('', xy=(120,410), xytext=(56,410), arrowprops=arrow_kwargs)
    ax.annotate('', xy=(56,346), xytext=(56,410), arrowprops=arrow_kwargs)
    ax.text(89,433,'UMAP1',ha='center',va='center',fontsize=7.2)
    ax.text(37,378,'UMAP2',ha='center',va='center',fontsize=7.2,rotation=90)

    legend = fig.add_axes(rect(473,61,140,347))
    legend.set_xlim(473,613)
    legend.set_ylim(408,61)
    legend.set_axis_off()
    legend.set_label('A | cell-type key')
    legend.text(477,77,'Major cell type:',fontsize=8.8,va='center')
    count = np.bincount(types, minlength=7)
    total = len(types)
    for idx, (name, y) in enumerate(zip(data['cell_types'], [106,149,191,234,278,321,365])):
        legend.add_patch(Rectangle((477,y-8),16,16,facecolor=style['palette'][str(name)],
                                   edgecolor='none'))
        legend.text(496,y,str(name),fontsize=7.1,ha='left',va='center')
        legend.text(496,y+17,f'({count[idx]:,}, {100 * count[idx] / total:.1f}%)',
                    fontsize=6.95,ha='left',va='center')
    return ax


def draw_panel_c(fig, style, data):
    xy, expr = data['xy'], data['expression']
    axes = []
    cmap = plt.get_cmap(style['expression_cmap'])
    for idx, (gene, max_value) in enumerate(zip(data['genes'], data['vmax'])):
        row, col = divmod(idx, 3)
        x, y = 20 + 302 * col, 496 + 248 * row
        ax = embedding_axis(fig, (x,y,240,214), (20,455), (431,20))
        ax.set_label(f'C | {gene}')
        scatter = ax.scatter(xy[:,0],xy[:,1],c=expr[:,idx],vmin=0,vmax=float(max_value),
                             cmap=cmap,s=.065,marker='o',linewidths=0,
                             rasterized=True)
        scatter.set_gid('expression_' + str(gene))
        figure_text(fig,x+120,y-13,str(gene),fontsize=8.2,fontstyle='italic',
                    ha='center',va='center')
        cax = fig.add_axes(rect(x+248,y+55,14,104))
        cax.set_label(f'C | {gene} expression scale')
        cb = fig.colorbar(scatter,cax=cax,ticks=[0,float(max_value)/2,float(max_value)])
        cb.set_ticklabels(['0.0',f'{float(max_value)/2:.1f}',f'{float(max_value):.1f}'])
        cb.outline.set_visible(False)
        cax.tick_params(length=0,pad=1.6,labelsize=6.25)
        axes.append(ax)
    return axes


def build_figure():
    """Build a live Matplotlib figure without exporting or opening anything."""
    from panel_quant import draw_panel_b, draw_panel_d
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    configure_style(style)
    data = load_embedding(BASE)
    fig = plt.figure(figsize=style['canvas_inches'])
    draw_panel_a(fig, style, data)
    draw_panel_b(fig, style, BASE)
    draw_panel_c(fig, style, data)
    draw_panel_d(fig, style, BASE)
    for letter, x, y in [('A',12,12),('B',620,12),('C',12,463),('D',919,463)]:
        figure_text(fig,x,y,letter,fontsize=style['panel_label_size'],
                    fontweight='normal',ha='left',va='top')
    figure_text(fig,14,969,'Synthetic demonstration | aesthetic reconstruction',
                fontsize=4.6,color='#777777',ha='left',va='bottom')
    return fig, data


def main():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    fig, data = build_figure()
    # Fixed output names let Tavotto connect the script and its exported figure.
    previous_directory = Path.cwd()
    try:
        os.chdir(BASE)
        fig.savefig('Fig1.pdf', dpi=600,
                    metadata={'Title':'Single-cell figure aesthetic reconstruction',
                              'Subject':'Synthetic demonstration; no empirical results.'})
        fig.savefig('Fig1.svg', dpi=600)
        fig.savefig('Fig1.png', dpi=style['dpi'])
        fig.savefig('Fig1.tiff', dpi=style['dpi'],pil_kwargs={'compression':'tiff_lzw'})
        fig.savefig('Fig1_preview.png', dpi=style['preview_dpi'])
    finally:
        os.chdir(previous_directory)
        plt.close(fig)
    print(f'Exported Fig1 PDF/SVG/PNG/TIFF/preview; {len(data["xy"]):,} demonstration points.')


if __name__ == '__main__':
    main()
