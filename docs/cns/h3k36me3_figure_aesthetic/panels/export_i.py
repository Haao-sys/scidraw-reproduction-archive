"""Panel i · 处理组 Pol II 密度
信号为模拟示例。 仅供版式参考。分图将标题和图例移到坐标轴外，调整字号以避开峰顶。
修改位置见 各处理组沿 TSS 至 TES 的 Pol II 信号。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_i.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (COLORS, FIGSIZE, LOGICAL_DPI, apply_style, ax_at, colored_title, gaussian, panel_letter, profile_curves, profile_x, set_profile_ticks)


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
    panel_letter(fig, "i", 500, 1370)
    profile_panel(fig, 540, 1450, 560, 300,
                  [("Pol II", COLORS["ko"])], None, "Pol II reads density", (0, 18),
                  ["No treatment", "Flavopiridol", "THZ1", "High salt"],
                  [COLORS["no_treatment"], COLORS["flavopiridol"], COLORS["thz1"], COLORS["high_salt"]], kind="standard")
    # Overwrite the generated 3-curve default with treatment curves for i.
    ax_i = fig.axes[-1]
    for line in ax_i.lines:
        line.remove()
    xx = profile_x()
    base = 1.2 + gaussian(xx, 0.0, 0.11, 15.8) + gaussian(xx, 3.2, 0.28, 1.4)
    for scale, label, color in zip([1.0, .64, .52, .48], ["No treatment", "Flavopiridol", "THZ1", "High salt"],
                                    [COLORS["no_treatment"], COLORS["flavopiridol"], COLORS["thz1"], COLORS["high_salt"]]):
        ax_i.plot(xx, 1.1 + scale * (base - 1.1), color=color, lw=1.55, label=label)
    ax_i.legend(loc="upper right", fontsize=6.4, frameon=False, handlelength=2.2, borderpad=0.15)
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
        fig.savefig(out / f"panel_i.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
