"""Panel d · 组蛋白修饰与表达量
信号为模拟示例。 仅供版式参考。分图重新安排了热图标题、刻度和色标间距。
修改位置见 三组修饰信号与 Expression 色带。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_d.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (FIGSIZE, H, LOGICAL_DPI, PX_TO_PT, W, apply_style, ax_at, bounds, frame_axis, heat_data, heatmap_panel, mpl, np, panel_letter)


# Fig1.py · L213–241
def panel_d(fig):
    panel_letter(fig, "d", 642, 398)
    x0, y0, w, h, gap = 686, 430, 106, 330, 12
    mats = [heat_data(11, strength=0.85), heat_data(12, strength=1.0),
            heat_data(13, strength=0.55)]
    titles = ["H3K27ac", "H3K27me3", "H3K9me3"]
    for i, (mat, title) in enumerate(zip(mats, titles)):
        ax = ax_at(fig, x0 + i * (w + gap), y0, w, h)
        heatmap_panel(ax, mat, "Blues", 0, 1.0, title, xlabels=(i == 1))
        ax.title.set_fontsize(7.1)
        ax.axhline(h * 0.47, color="white", lw=1.1)
    ax = ax_at(fig, x0 + 3 * (w + gap), y0, 116, h)
    expr = np.concatenate([np.linspace(0.7, 1, 35), np.linspace(0.2, -0.8, 85)]).reshape(-1, 1)
    ax.imshow(expr, aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1, origin="upper")
    ax.set_xticks([]); ax.set_yticks([]); frame_axis(ax, full=True)
    ax.set_title("Expression", fontsize=8.6, fontweight="bold", pad=4)
    ax.axhline(34.5, color="white", lw=1.1)
    fig.text(658 / W, 1 - 505 / H, "Cluster 1", rotation=90, ha="center", va="center",
             fontsize=7.3 * PX_TO_PT, fontweight="bold")
    fig.text(658 / W, 1 - 675 / H, "Cluster 2", rotation=90, ha="center", va="center",
             fontsize=7.3 * PX_TO_PT, fontweight="bold")
    for i, (cmap, label) in enumerate([("Blues", "Norm. RRPM"), ("RdBu_r", "Z score")]):
        cax = ax_at(fig, x0 + i * 150, 775, 110, 12)
        sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1) if i == 0 else mpl.colors.Normalize(-1, 1),
                                    cmap=cmap)
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
        cb.set_ticks([0, 0.5, 1] if i == 0 else [-1, 0, 1])
        cb.ax.tick_params(length=1.5, width=0.4, labelsize=6)
        cb.set_label(label, fontsize=7, fontweight="bold", labelpad=1)

def build_panel():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    panel_d(fig)
    # Single-panel typography. Keep the original data, scales and colors.
    tag = fig.texts[0]
    tag.set_fontsize(9)

    for ax in fig.axes[:3]:
        ax.tick_params(axis="x", labelsize=5.9, rotation=58, pad=1)
        ax.title.set_fontsize(7.5)

    for j,ax in enumerate(fig.axes[:4]):
        ax.set_position(bounds(686 + j*173, 430, 152, 330))
        ax.title.set_fontsize(7.2)
    for j,ax in enumerate(fig.axes[4:]):
        ax.set_position(bounds(715 + j*360, 854, 230, 14))
        ax.xaxis.label.set_fontsize(6.8)
    for t in fig.texts[1:]:
        t.set_x(661/W)
        t.set_fontsize(6.5)
    tag.set_position((612/W,1-380/H))

    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_d.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
