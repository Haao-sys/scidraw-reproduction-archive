"""Panel b · 细胞亚群关联网络
队列和网络使用演示数值。 仅供版式参考。
修改位置见 节点、分类、坐标、节点大小和边。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_b.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_b import (LineCollection, Rectangle, _network_data, _shades, np)
from Fig1 import (PALETTE, STYLE, Text, configure_style)


# panel_b.py · L130–190
def draw_panel_b(fig, palette):
    """Draw panel b and return its axes and serialisable example data."""
    shades = _shades(palette)
    points, area, colours, records, edges = _network_data(shades)
    region = [0.039, 0.320, 0.398, 0.273]
    ax = fig.add_axes(region, label="b_network")
    x_span = (region[2] * fig.get_figwidth()) / (
        region[3] * fig.get_figheight()
    )
    # Both dimensions use equal physical scale, and the axes frame remains at
    # the specified figure coordinates.
    ax.set_xlim(0, x_span)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylabel("classification of subclusters", fontsize=11.5, labelpad=5)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
        spine.set_color("#242424")
    segments = [[points[first], points[second]] for first, second in edges]
    ax.add_collection(LineCollection(
        segments, colors="#a6a6a6", linewidths=0.70, alpha=0.57,
        zorder=1, capstyle="round",
    ))
    # Large nodes are drawn first, so small subclusters remain visible.
    order = np.argsort(area)[::-1]
    ax.scatter(
        points[order, 0], points[order, 1], s=area[order],
        c=np.asarray(colours)[order], edgecolors="#9a9a9a", linewidths=0.30,
        alpha=1.0, zorder=2, clip_on=True,
    )
    axes = [ax]
    positions = [0.059, 0.160, 0.260, 0.360]
    for left, (name, ramp) in zip(positions, shades.items()):
        legend_ax = fig.add_axes(
            [left, 0.294, 0.057, 0.0105], label=f"b_legend_{name}"
        )
        for idx, colour in enumerate(ramp):
            legend_ax.add_patch(Rectangle(
                (idx / 4, 0), 0.25, 1, facecolor=colour, edgecolor="none"
            ))
        legend_ax.add_patch(Rectangle(
            (0, 0), 1, 1, facecolor="none", edgecolor="#8a8a8a",
            linewidth=0.45, clip_on=False,
        ))
        legend_ax.set_xlim(0, 1)
        legend_ax.set_ylim(0, 1)
        legend_ax.set_axis_off()
        fig.text(
            left + 0.0285, 0.289, name, ha="center", va="top",
            fontsize=10.5,
        )
        axes.append(legend_ax)
    return axes, {
        "description": "Synthetic example subcluster network for aesthetic reconstruction.",
        "seed": 1047, "nodes": records,
        "edges": [[int(a), int(b)] for a, b in edges],
        "family_colours": shades,
    }

def build_panel():
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    draw_panel_b(fig, PALETTE)
    (label, x, y) = ('b', 0.012, 0.623)
    fig.text(x, y, label, fontsize=23.5, ha='left', va='top', fontweight='normal')
    for text in fig.findobj(Text):
        text.set_fontsize(text.get_fontsize() * STYLE['typography_scale'])
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_b.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
