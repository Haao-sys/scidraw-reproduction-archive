"""Panel b · WT、Setd2 KO 与 IgG
信号为模拟示例。 仅供版式参考。分图重新安排了热图标题、刻度和色标间距。
修改位置见 heat_data() 的三组排序信号。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_b.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (FIGSIZE, H, LOGICAL_DPI, PX_TO_PT, W, apply_style, ax_at, heat_data, heatmap_panel, mpl, panel_letter)


# Fig1.py · L192–210
def panel_b(fig):
    panel_letter(fig, "b", 8, 398)
    x0, y0, w, h, gap = 96, 430, 136, 330, 12
    mats = [heat_data(1, strength=1.0), heat_data(2, strength=0.64), heat_data(3, strength=0.08)]
    titles = ["WT", r"$\it{Setd2}$ KO", "IgG WT"]
    axes = []
    for i, (mat, title) in enumerate(zip(mats, titles)):
        ax = ax_at(fig, x0 + i * (w + gap), y0, w, h)
        heatmap_panel(ax, mat, "Blues", 0, 1.0, title, xlabels=(i == 1))
        axes.append(ax)
    cax = ax_at(fig, x0 + 3 * (w + gap) - 8, y0, 20, h)
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1), cmap="Blues")
    cb = fig.colorbar(sm, cax=cax)
    cb.set_ticks([0.2, 0.4, 0.6, 0.8, 1.0])
    cb.set_ticklabels(["50", "100", "150", "200", "250"])
    cb.set_label("Norm. RRPM", fontweight="bold", labelpad=3)
    cb.ax.tick_params(length=2, width=0.5, labelsize=7)
    fig.text(86 / W, 1 - 590 / H, "H3K36me3\nNorm. RRPM", rotation=90,
             ha="center", va="center", fontsize=8 * PX_TO_PT, fontweight="bold")

def build_panel():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    panel_b(fig)
    # Single-panel typography. Keep the original data, scales and colors.
    tag = fig.texts[0]
    tag.set_fontsize(9)

    for ax in fig.axes[:3]:
        ax.tick_params(axis="x", labelsize=5.9, rotation=58, pad=1)
        ax.title.set_fontsize(7.5)

    fig.texts[1].set_x(52/W)
    fig.texts[1].set_fontsize(6.8)
    tag.set_position((.01,1-379/H))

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
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
