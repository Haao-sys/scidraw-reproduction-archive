"""Panel D · Control 与 AD 细胞组成
点云按图形采样，表达量与细胞组成采用模拟值。 仅供版式参考。
修改位置见 composition_demo.csv 中各组样本的细胞组成。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_D.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_quant import (COHORTS, Rectangle, STACK_ORDER, _read_composition, _text, ensure_demo_tables, np, rect)
from Fig1 import (BASE, configure_style, figure_text, json)


# panel_quant.py · L235–285
def draw_panel_d(fig, style, base):
    """Draw a paired stacked composition chart from the demonstration CSV."""
    ensure_demo_tables(base)
    records = _read_composition(base)
    axes = []
    for index, condition in enumerate(("Control", "AD")):
        x_pixel = 989 if index == 0 else 1205
        width = 210 if index == 0 else 209
        ax = fig.add_axes(rect(x_pixel, 477, width, 381))
        axes.append(ax)
        x = np.arange(len(COHORTS))
        bottom = np.zeros(len(COHORTS))
        for cell_type in STACK_ORDER:
            heights = np.asarray([records[condition, cohort, cell_type] for cohort in COHORTS])
            ax.bar(x, heights, bottom=bottom, width=.75,
                   color=style["palette"][cell_type], edgecolor="white", linewidth=.12)
            bottom += heights
        ax.axvline(.5, color="#A8A8A8", lw=.5, linestyle=(0, (4, 3)), zorder=5)
        ax.set(xlim=(-.65, 5.65), ylim=(0, 1), xticks=x,
               yticks=np.linspace(0, 1, 5))
        ax.set_xticklabels(COHORTS, rotation=31, ha="right", fontsize=5.6)
        ax.tick_params(axis="x", length=0, pad=2.4)
        ax.tick_params(axis="y", length=2.0, width=.5, pad=1.5, labelsize=6.0)
        if index == 0:
            ax.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
            ax.set_ylabel("Proportion", fontsize=6.7, labelpad=1.5)
        else:
            ax.set_yticklabels([])
            ax.tick_params(axis="y", length=0)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#555555")
            spine.set_linewidth(.45)
        _text(fig, x_pixel + width / 2, 466, condition,
              ha="center", va="center", fontsize=8.2,
              color="#1B779C" if index == 0 else "#A32835")

    _text(fig, 1009, 943, "Cell type", fontsize=5.8, ha="left", va="center")
    legend_positions = (
        ("Excitatory", 1065, 934), ("Inhibitory", 1144, 934),
        ("Astrocyte", 1221, 934), ("Oligodendrocyte", 1301, 934),
        ("OPC", 1065, 953), ("Microglia", 1144, 953),
        ("Vascular", 1221, 953),
    )
    for cell_type, x, y in legend_positions:
        fig.add_artist(Rectangle((x / 1440, 1 - (y + 6) / 970),
                                 13 / 1440, 13 / 970,
                                 transform=fig.transFigure,
                                 facecolor=style["palette"][cell_type], edgecolor="none"))
        _text(fig, x + 18, y, cell_type, ha="left", va="center", fontsize=5.5)
    return axes

def build_panel():
    style = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
    configure_style(style)
    fig = plt.figure(figsize=style['canvas_inches'])
    draw_panel_d(fig, style, BASE)
    (letter, x, y) = ('D', 919, 463)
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
        fig.savefig(out / f"panel_D.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
