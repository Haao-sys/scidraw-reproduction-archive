"""Panel G · 神经元拟时序趋势
曲线、点云和统计标注来自参考图估读，未重新做统计检验。 仅供版式参考。
修改位置见 两组轨迹的横坐标与曲线值。source_data/panel_g_im_l2_4_curve.csv、source_data/panel_g_im_exn1_curve.csv。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_G.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_trajectory import (HET, PT, SX, axes, original_box, read_rows, swatch, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_trajectory.py · L101–115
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

# panel_trajectory.py · L74–98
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

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_g(fig)
    (letter, x, y) = ('G', 1195, 1086)
    panel(fig, letter, x, y)
    return fig

def export(dpi=720, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_G.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
