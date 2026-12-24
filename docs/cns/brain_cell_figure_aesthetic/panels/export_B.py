"""Panel B · 七类脑细胞的 marker 表达
点云按图形采样，表达量与细胞组成采用模拟值。 仅供版式参考。
修改位置见 marker_demo.csv 中的表达比例和平均表达量。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_B.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_quant import (CELL_TYPES, GENE_FAMILIES, LinearSegmentedColormap, Normalize, Rectangle, _read_markers, _text, ensure_demo_tables, np, rect)
from Fig1 import (BASE, configure_style, figure_text, json)


# panel_quant.py · L171–232
def draw_panel_b(fig, style, base):
    """Draw seven marker triplets from source_data/marker_demo.csv."""
    ensure_demo_tables(base)
    records = _read_markers(base)
    cmap = LinearSegmentedColormap.from_list("marker_expression", [
        "#F3D63A", "#EE9839", "#DF5260", "#9D164E", "#25213D",
    ])
    expression_values = [values[1] for values in records.values()]
    lo, hi = min(0.0, min(expression_values)), max(expression_values)
    norm = Normalize(vmin=lo, vmax=max(hi, lo + 1e-6))
    max_area = float(style.get("dot_percent_max_area", 76))
    axes = []
    for family_index, (family, genes) in enumerate(GENE_FAMILIES):
        ax = fig.add_axes(rect(775 + family_index * 80, 40, 73, 295))
        axes.append(ax)
        xs, ys, percentages, expressions = [], [], [], []
        for gene_index, gene in enumerate(genes):
            for row_index, cell_type in enumerate(CELL_TYPES):
                percent, expression = records[cell_type, gene]
                xs.append(gene_index)
                ys.append(row_index)
                percentages.append(percent)
                expressions.append(expression)
        ax.scatter(xs, ys, s=np.asarray(percentages) * max_area / 100,
                   c=expressions, cmap=cmap, norm=norm,
                   edgecolors="#292929", linewidths=.35, zorder=3)
        ax.set(xlim=(-.55, 2.55), ylim=(6.6, -.6),
               xticks=np.arange(3), yticks=[])
        ax.set_xticklabels(genes, rotation=90, fontsize=7.2, fontstyle="italic")
        ax.tick_params(axis="x", length=2.1, width=.45, pad=1.6)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#424242")
            spine.set_linewidth(.5)

    # The aligned annotation band is a separate axis, so labels are unclipped.
    band = fig.add_axes(rect(757, 40, 13, 295))
    band.set(xlim=(0, 1), ylim=(6.6, -.6))
    for row_index, cell_type in enumerate(CELL_TYPES):
        band.add_patch(Rectangle((0, row_index - .6), 1, 1.2,
                                 facecolor=style["palette"][cell_type],
                                 edgecolor="none"))
        center_y = 40 + (row_index + .6) * 295 / 7.2
        _text(fig, 751, center_y, cell_type, ha="right", va="center", fontsize=7.3)
    band.axis("off")

    _text(fig, 1377, 51, "Percent\nExpressed", ha="center", va="top", fontsize=7.3)
    legend = fig.add_axes(rect(1350, 90, 82, 106))
    legend.set(xlim=(0, 82), ylim=(106, 0))
    for percent, y in zip((25, 50, 75, 100), (10, 36, 61, 91)):
        legend.scatter([18], [y], s=percent * max_area / 100,
                       facecolors="#D0D0D0", edgecolors="#474747", linewidths=.4)
        legend.text(34, y, f"{percent}%", ha="left", va="center", fontsize=6.8)
    legend.axis("off")
    _text(fig, 1377, 216, "Average\nExpression", ha="center", va="top", fontsize=7.2)
    cb = fig.add_axes(rect(1360, 258, 20, 134))
    cb.imshow(np.linspace(1, 0, 256)[:, None], cmap=cmap, norm=Normalize(0, 1),
              aspect="auto", extent=(0, 1, 0, 1))
    cb.set_axis_off()
    for y, label in ((261, "High"), (325, "Mid"), (389, "Low")):
        _text(fig, 1387, y, label, ha="left", va="center", fontsize=6.8)
    return axes

def build_panel():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    configure_style(style)
    fig = plt.figure(figsize=style['canvas_inches'])
    draw_panel_b(fig, style, BASE)
    (letter, x, y) = ('B', 620, 12)
    figure_text(fig, x, y, letter, fontsize=style['panel_label_size'], fontweight='normal', ha='left', va='top')
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_B.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
