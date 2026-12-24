"""Panel a · CUT&Tag · Abcam
信号为模拟示例。 仅供版式参考。分图将标题和图例移到坐标轴外，调整字号以避开峰顶。
修改位置见 profile_curves() 的 WT、Setd2 KO 和 IgG 信号。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_a.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (COLORS, FIGSIZE, LOGICAL_DPI, apply_style, ax_at, colored_title, panel_letter, profile_curves, set_profile_ticks)


# Fig1.py · L157–168
def profile_panel(fig, x, y, w, h, title_parts, curves, ylabel, ylim, labels, colors, kind="standard"):
    ax = ax_at(fig, x, y, w, h)
    set_profile_ticks(ax, ylabel, ylim)
    xx, generated = profile_curves(kind)
    if curves is None:
        curves = generated
    for yy, label, color in zip(curves, labels, colors):
        ax.plot(xx, yy, color=color, lw=1.55, label=label, solid_capstyle="round")
    colored_title(ax, title_parts)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.95), fontsize=6.4,
              handlelength=2.2, borderpad=0.15, labelspacing=0.18, handletextpad=0.45)
    return ax

def build_panel():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    panel_letter(fig, "a", 8, 14)
    profile_panel(fig, 105, 38, 500, 285,
                  [("H3K36me3 ", "#111111"), ("CUT&Tag", COLORS["ko"]), (" (Abcam)", "#111111")],
                  None, "H3K36me3 Norm. RRPM", (0, 280),
                  ["H3K36me3_WT", r"H3K36me3_$\it{Setd2}$ KO", "IgG_WT"],
                  [COLORS["wt"], COLORS["ko"], COLORS["igg"]])
    from matplotlib.offsetbox import AnchoredOffsetbox
    ax = fig.axes[-1]
    for title in ax.artists:
        if isinstance(title, AnchoredOffsetbox):
            title.set_bbox_to_anchor((.5, 1.18), transform=ax.transAxes)
    # Single-panel typography. Keep the original data, scales and colors.
    tag = fig.texts[0]
    tag.set_fontsize(9)

    ax.yaxis.label.set_fontsize(7.3)
    ax.set_yticks(ax.get_yticks()[(ax.get_yticks()>=ax.get_ylim()[0]) & (ax.get_yticks()<=ax.get_ylim()[1])])
    ax.tick_params(axis="x", labelsize=6.5)
    pos = ax.get_position()
    tag.set_position((pos.x0-.061, pos.y1+.019))
    ax.legend(loc="upper left", bbox_to_anchor=(1.01,1), fontsize=6.6,
              borderaxespad=.1, handlelength=1.7, handletextpad=.4)

    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_a.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
