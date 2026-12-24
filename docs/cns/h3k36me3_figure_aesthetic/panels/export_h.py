"""Panel h · 抗体标记与建库示意
信号为模拟示例。 仅供版式参考。分图给顶部图形和下方文字增加了间距。
修改位置见 workflow() 中的图形和文字。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_h.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (COLORS, Circle, FIGSIZE, FancyArrowPatch, LOGICAL_DPI, apply_style, ax_at, panel_letter)


# Fig1.py · L308–345
def workflow(fig):
    panel_letter(fig, "h", 8, 1370)
    ax = ax_at(fig, 55, 1400, 330, 470, frame=False)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_axis_off()
    # Cell cluster
    for cx, cy, r, fc in [(0.34, 0.91, 0.065, "#F2F2F2"), (0.47, 0.94, 0.07, "#FFFFFF"),
                          (0.56, 0.88, 0.075, "#777777"), (0.25, 0.84, 0.065, "#FFFFFF"),
                          (0.44, 0.85, 0.075, "#8F8F8F")]:
        ax.add_patch(Circle((cx, cy), r, facecolor=fc, edgecolor="#111111", lw=1.2))
    ax.add_patch(FancyArrowPatch((0.45, 0.79), (0.45, 0.69), arrowstyle="-|>", mutation_scale=13,
                                 lw=1.5, color="#111111"))
    ax.text(0.57, 0.74, "Lysis", fontsize=7.5, fontweight="bold", va="center")
    # Lysed material
    for cx, cy, r, fc in [(0.33, 0.64, 0.05, "#767676"), (0.44, 0.66, 0.06, "#999999"),
                          (0.52, 0.61, 0.05, "#B2B2B2"), (0.62, 0.66, 0.045, "#7B7B7B")]:
        ax.add_patch(Circle((cx, cy), r, facecolor=fc, edgecolor="#111111", lw=1.1))
    # Antibodies
    ax.add_patch(FancyArrowPatch((0.45, 0.56), (0.45, 0.48), arrowstyle="-|>", mutation_scale=11,
                                 lw=1.3, color="#111111"))
    for color, yy, label in [("#4778C9", 0.44, "1° Antibody"), ("#E3373B", 0.34, "2° Antibody")]:
        ax.plot([0.39, 0.45, 0.51], [yy, yy + 0.04, yy], color=color, lw=2.0)
        ax.text(0.58, yy + 0.01, label, fontsize=7.1, fontweight="bold", va="center")
        ax.add_patch(FancyArrowPatch((0.45, yy - 0.04), (0.45, yy - 0.10), arrowstyle="-|>", mutation_scale=10,
                                     lw=1.1, color="#111111"))
    # Tn5/pA and treatment
    ax.add_patch(Circle((0.41, 0.22), 0.045, facecolor="#72B4DC", edgecolor="#111111", lw=0.8))
    ax.add_patch(Circle((0.51, 0.22), 0.045, facecolor="#E05B5D", edgecolor="#111111", lw=0.8))
    ax.text(0.46, 0.22, "Tn5", fontsize=6.2, fontweight="bold", ha="center", va="center")
    ax.text(0.63, 0.22, "pA", fontsize=7.0, fontweight="bold", va="center")
    ax.text(0.08, 0.12, "Treatment", color=COLORS["ko"], fontsize=7.0, fontweight="bold")
    ax.text(0.56, 0.12, "Cdk inhibitor", color=COLORS["ko"], fontsize=7.0, fontweight="bold")
    ax.text(0.56, 0.075, "High salt", color=COLORS["ko"], fontsize=7.0, fontweight="bold")
    ax.add_patch(FancyArrowPatch((0.45, 0.17), (0.45, 0.08), arrowstyle="-|>", mutation_scale=11,
                                 lw=1.3, color=COLORS["ko"]))
    ax.add_patch(FancyArrowPatch((0.45, 0.07), (0.45, -0.01), arrowstyle="-|>", mutation_scale=11,
                                 lw=1.3, color="#111111"))
    ax.text(0.45, 0.03, "Tagmentation", fontsize=7.2, fontweight="bold", ha="center")
    ax.text(0.45, -0.01, "Library construction", fontsize=7.2, fontweight="bold", ha="center")

def build_panel():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    workflow(fig)
    # Single-panel typography. Keep the original data, scales and colors.
    tag = fig.texts[0]
    tag.set_fontsize(9)

    ax = fig.axes[0]
    ax.set_ylim(-.12,1.035)
    for t in ax.texts:
        if t.get_text()=="Library construction": t.set_y(-.08)
        if t.get_text()=="Tagmentation": t.set_y(-.017)
        if t.get_text()=="Treatment": t.set_x(-.01)
        if t.get_text() in ("High salt","Cdk inhibitor","Treatment"): t.set_fontsize(6.2)

    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_h.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
