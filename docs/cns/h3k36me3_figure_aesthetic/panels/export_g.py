"""Panel g · Cul1、Tra2a 与 Gars 位点
信号为模拟示例。 仅供版式参考。分图放大了轨道组名，并移到行标签左侧。
修改位置见 draw_tracks() 中的坐标、信号与基因模型。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_g.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (COLORS, FIGSIZE, H, LOGICAL_DPI, PX_TO_PT, Rectangle, W, apply_style, ax_at, np, panel_letter)


# Fig1.py · L290–296
def panel_g(fig):
    panel_letter(fig, "g", 8, 820)
    rows = ["WT", r"$\it{Setd2}$ KO", "IgG", "WT", r"$\it{Setd2}$ KO", "IgG", "WT", r"$\it{Setd2}$ KO", "IgG"]
    palette = [COLORS["wt"], COLORS["ko"], COLORS["igg"]] * 3
    draw_tracks(fig, 170, 850, 1610, 490, ["Cul1", "Tra2a", "Gars"], rows,
                ["CUT&Tag", "N-ChIP-Rx"], palette, ["0 – 550", "0 – 550", "0 – 900"],
                ["Cul1", "Tra2a", "Gars"], seed=21)

# Fig1.py · L244–287
def draw_tracks(fig, x, y, w, h, loci, rows, group_names, palette, scale_texts, gene_names, seed=4):
    """Draw a compact genome-browser style block with three aligned loci."""
    rng = np.random.default_rng(seed)
    gap = 22
    locus_w = (w - 2 * gap) / 3
    for j, locus in enumerate(loci):
        lx = x + j * (locus_w + gap)
        ax = ax_at(fig, lx, y, locus_w, h, frame=False)
        ax.set_xlim(0, 100); ax.set_ylim(0, len(rows) + 2); ax.set_axis_off()
        ax.add_patch(Rectangle((8, 0.45), 83, len(rows) + 1.1, facecolor=COLORS["track_bg"],
                               edgecolor="none", alpha=0.9, transform=ax.transData))
        ax.axvspan(3, 12, color=COLORS["peak_bg"], alpha=0.9, lw=0)
        ax.axvspan(64, 73, color=COLORS["peak_bg"], alpha=0.9, lw=0)
        ax.text(1, len(rows) + 1.65, scale_texts[j], fontsize=7.0, fontweight="bold", va="center")
        xx = np.linspace(0, 100, 520)
        for ri, (label, color) in enumerate(zip(rows, palette)):
            base = len(rows) - ri - 0.28
            noise = rng.gamma(0.65, 0.05, len(xx))
            peak1 = (1.3 + 0.6 * rng.random()) * np.exp(-0.5 * ((xx - (8 + 3 * rng.random())) / (1.2 + 0.7 * rng.random())) ** 2)
            peak2 = (0.65 + 1.2 * rng.random()) * np.exp(-0.5 * ((xx - (64 + 6 * rng.random())) / (2.5 + 3 * rng.random())) ** 2)
            if "IgG" in label:
                sig = 0.25 * (noise + peak1 + peak2)
            elif "KO" in label:
                sig = 0.55 * (noise + 0.7 * peak1 + 0.9 * peak2)
            else:
                sig = noise + peak1 + peak2
            ax.hlines(base, 0, 100, color="#9AA3B0", lw=0.32, alpha=0.8)
            ax.fill_between(xx, base, base + sig, step="mid", color=color, alpha=0.94, lw=0)
            if j == 0:
                ax.text(-2.7, base + 0.05, label, fontsize=6.7, ha="right", va="center", clip_on=False)
        # gene model
        gy = 0.30
        ax.hlines(gy, 10, 91, color=COLORS["gene"], lw=1.1)
        for exon in [(17, 20), (34, 37), (55, 63), (75, 82)]:
            ax.add_patch(Rectangle((exon[0], gy - 0.12), exon[1] - exon[0], 0.24,
                                   color=COLORS["gene"], lw=0))
        ax.text(51, -0.12, gene_names[j], fontsize=8.0, fontweight="bold", style="italic",
                ha="center", va="top")
    if group_names:
        fig.text((x - 47) / W, 1 - (y + h * 0.42) / H, group_names[0], rotation=90,
                 ha="center", va="center", fontsize=8.2 * PX_TO_PT, fontweight="bold", color=COLORS["ko"])
        if len(group_names) > 1:
            fig.text((x - 47) / W, 1 - (y + h * 0.72) / H, group_names[1], rotation=90,
                     ha="center", va="center", fontsize=8.2 * PX_TO_PT, fontweight="bold", color=COLORS["ko"])

def build_panel():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    panel_g(fig)
    # Single-panel typography. Keep the original data, scales and colors.
    tag = fig.texts[0]
    tag.set_fontsize(9)

    for t in fig.texts[1:]:
        t.set_x(-.009)
        t.set_fontsize(6.6)
    tag.set_x(-.014)

    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_g.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
