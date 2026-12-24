"""Panel F · IP 与 IgG 富集量
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 REPLICATES 中 F 组的重复值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_F.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_validation import (LAVENDER, MINT, PURPLE, REPLICATES, TEAL, _bar_points, _bracket, axes, legend, np, simple_axis)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_validation.py · L66–122
def draw_validation(fig):
    # F — qPCR-like enrichment; each source group uses three visible replicates.
    ax = axes(fig, 514, 1008, 335, 338, name='F_validation')
    simple_axis(ax)
    ax.set_xlim(0, 335)
    ax.set_ylim(0, 1.2)
    ax.set_yticks(np.arange(0, 1.201, .2))
    ax.set_yticklabels([f'{n:.1f}' for n in np.arange(0, 1.201, .2)])
    ax.set_xticks([77, 256], ['786-O', 'OS-RC-2'])
    ax.tick_params(axis='x', pad=3)
    ax.set_ylabel('%Input', labelpad=6, fontweight='normal')
    for x, record, fill, point in [
        (43, REPLICATES[0], MINT, TEAL),
        (110, REPLICATES[1], LAVENDER, PURPLE),
        (222, REPLICATES[2], MINT, TEAL),
        (290, REPLICATES[3], LAVENDER, PURPLE),
    ]:
        _bar_points(ax, x, record[3], fill, point, width=44, spread=14)
    _bracket(ax, 43, 110, .785, .075, .61, '<0.001', .865)
    _bracket(ax, 222, 290, .785, .075, .715, '<0.001', .865)
    legend(fig, 548, 1019, [('IgG', TEAL), ('IP', PURPLE)], size=22, dy=27,
           marker_px=16)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_validation(fig)
    (letter, x, y) = ('F', 433, 974)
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
        fig.savefig(out / f"panel_F.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
