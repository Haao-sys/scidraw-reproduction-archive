"""Aesthetic reproduction template for the attached H3K36me3 multi-panel figure.

The data in this file are deterministic layout-only examples. Replace the arrays in
``build_*`` functions with measured profiles, matrices and genomic tracks while
keeping the geometry and style tokens unchanged.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Rectangle
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
import numpy as np


ROOT = Path(__file__).resolve().parent
W, H = 1880.0, 2500.0
FIGSIZE = (7.52, 10.0)
LOGICAL_DPI = W / FIGSIZE[0]
PX_TO_PT = 72.0 / LOGICAL_DPI

COLORS = {
    "wt": "#2737C7",
    "ko": "#F13D43",
    "igg": "#3E9D48",
    "no_treatment": "#2C2E86",
    "flavopiridol": "#42A6E6",
    "thz1": "#8FEA99",
    "high_salt": "#F1A12B",
    "track_bg": "#DCEAF5",
    "peak_bg": "#FBE9DA",
    "gene": "#233AA8",
    "text": "#111111",
}


def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "Liberation Sans"],
        "font.size": 7.5,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "axes.unicode_minus": False,
        "legend.frameon": False,
        "legend.handlelength": 2.1,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })


def bounds(x, y, w, h):
    return [x / W, 1.0 - (y + h) / H, w / W, h / H]


def ax_at(fig, x, y, w, h, frame=True):
    ax = fig.add_axes(bounds(x, y, w, h))
    if not frame:
        ax.set_axis_off()
    return ax


def panel_letter(fig, letter, x, y):
    fig.text(x / W, 1 - y / H, letter, ha="left", va="top",
             fontsize=16 * PX_TO_PT, fontweight="bold", color=COLORS["text"])


def colored_title(ax, parts, y=1.035):
    boxes = [TextArea(txt, textprops={"fontsize": 9.0, "fontweight": "bold", "color": color})
             for txt, color in parts]
    pack = HPacker(children=boxes, align="center", pad=0, sep=0)
    anchored = AnchoredOffsetbox(loc="upper center", child=pack, pad=0, frameon=False,
                                 bbox_to_anchor=(0.5, y), bbox_transform=ax.transAxes,
                                 borderpad=0)
    ax.add_artist(anchored)


def frame_axis(ax, full=True):
    for side, spine in ax.spines.items():
        spine.set_visible(full or side in ("left", "bottom"))
        spine.set_linewidth(0.65)
        spine.set_color("#171717")
    ax.tick_params(direction="out", length=2.6, width=0.55, pad=2.0)
    ax.grid(False)


def profile_x():
    return np.linspace(-5, 5, 600)


def gaussian(x, mu, sigma, amp):
    return amp * np.exp(-0.5 * ((x - mu) / sigma) ** 2)


def profile_curves(kind="standard"):
    x = profile_x()
    if kind == "standard":
        blue = 35 + gaussian(x, 0.0, 0.13, 215) + gaussian(x, 0.7, 0.65, 16) \
               + gaussian(x, 3.05, 0.13, 10) - gaussian(x, 3.15, 0.08, 8) \
               + 3 * np.sin(2.1 * x) * (x > 2.2)
        red = 24 + gaussian(x, 0.0, 0.16, 165) + gaussian(x, 0.8, 0.55, 10) \
              - gaussian(x, 3.1, 0.08, 4)
        green = 8 + gaussian(x, 0.0, 0.23, 7) + 0.8 * np.sin(1.2 * x)
        return x, [blue, red, green]
    if kind == "active":
        blue = 1500 + gaussian(x, 0.0, 0.10, 10500) + gaussian(x, 1.6, 0.9, 1200) \
               - gaussian(x, 3.0, 0.08, 1600) + gaussian(x, 3.3, 0.18, 650)
        red = 250 + gaussian(x, 0.0, 0.13, 4550) - gaussian(x, 3.0, 0.08, 200)
        return x, [blue, red]
    if kind == "chiprx":
        blue = 0.45 - gaussian(x, -1.3, 0.55, 0.14) + gaussian(x, 0.0, 0.10, 0.35) \
               + 0.29 * (1 / (1 + np.exp(-(x - 0.6)))) + 0.055 * np.sin(12 * x) \
               - gaussian(x, 3.0, 0.08, 0.28) + gaussian(x, 3.3, 0.15, 0.20)
        red = 0.10 + gaussian(x, 0.0, 0.14, 0.53) + 0.025 * np.sin(8 * x) \
              + gaussian(x, 3.5, 0.12, 0.04)
        green = 0.045 + gaussian(x, 0.0, 0.20, 0.025)
        return x, [blue, red, green]
    if kind == "xchiprx":
        blue = 5.6 - gaussian(x, -1.1, 0.65, 1.8) + gaussian(x, 0.0, 0.10, 4.1) \
               + 2.1 * (1 / (1 + np.exp(-(x - 0.4)))) - gaussian(x, 3.0, 0.08, 3.8) \
               + gaussian(x, 3.3, 0.16, 2.4) + 0.25 * np.sin(10 * x)
        red = 1.1 + gaussian(x, 0.0, 0.13, 2.4) + gaussian(x, 3.0, 0.12, 0.9) \
              + 0.17 * np.sin(9 * x)
        green = 0.55 + gaussian(x, 0.0, 0.22, 0.27)
        return x, [blue, red, green]
    raise ValueError(kind)


def set_profile_ticks(ax, ylabel, ylim):
    ax.set_xlim(-5, 5)
    ax.set_ylim(*ylim)
    ax.set_xticks([-5, 0, 3.2, 5])
    ax.set_xticklabels(["-5.0", "TSS", "TES", "5.0 Kb"])
    ax.set_ylabel(ylabel, fontweight="bold", labelpad=4)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontweight("bold")
    frame_axis(ax, full=True)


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


def heat_data(seed, rows=120, cols=220, strength=1.0):
    rng = np.random.default_rng(seed)
    xx = np.linspace(-5, 5, cols)
    center = gaussian(xx, 0.0, 0.26, 1.0) + 0.18 * gaussian(xx, 2.6, 0.7, 1.0)
    mat = np.outer(np.linspace(1.0, 0.35, rows), center)
    mat += rng.normal(0, 0.035, size=(rows, cols))
    mat = np.clip(mat, 0, None)
    return mat * strength


def heatmap_panel(ax, mat, cmap, vmin, vmax, title, xlabels=True):
    ax.imshow(mat, aspect="auto", origin="upper", cmap=cmap, vmin=vmin, vmax=vmax,
              extent=(-5, 5, 0, mat.shape[0]))
    ax.set_xlim(-5, 5)
    ax.set_yticks([])
    ax.set_xticks([-5, 0, 3.2, 5])
    ax.set_xticklabels(["-5.0", "TSS", "TES", "5.0 Kb"] if xlabels else [])
    frame_axis(ax, full=True)
    ax.set_title(title, fontsize=8.6, fontweight="bold", pad=4)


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


def panel_g(fig):
    panel_letter(fig, "g", 8, 820)
    rows = ["WT", r"$\it{Setd2}$ KO", "IgG", "WT", r"$\it{Setd2}$ KO", "IgG", "WT", r"$\it{Setd2}$ KO", "IgG"]
    palette = [COLORS["wt"], COLORS["ko"], COLORS["igg"]] * 3
    draw_tracks(fig, 170, 850, 1610, 490, ["Cul1", "Tra2a", "Gars"], rows,
                ["CUT&Tag", "N-ChIP-Rx"], palette, ["0 – 550", "0 – 550", "0 – 900"],
                ["Cul1", "Tra2a", "Gars"], seed=21)


def panel_k(fig):
    panel_letter(fig, "k", 8, 1910)
    rows = ["No treatment", "Flavopiridol", "THZ1", "High salt"] * 2
    palette = [COLORS["no_treatment"], COLORS["flavopiridol"], COLORS["thz1"], COLORS["high_salt"]] * 2
    draw_tracks(fig, 170, 1950, 1610, 500, ["Krba1", "Zfp398", "Ark1b3"], rows,
                ["Pol", "H3K36me3"], palette, ["0 – 25", "0 – 25", "0 – 25"],
                ["Krba1", "Zfp398", "Ark1b3"], seed=47)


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


def build_figure():
    apply_style()
    fig = plt.figure(figsize=FIGSIZE, dpi=LOGICAL_DPI, facecolor="white")
    # Top profile panels.
    panel_letter(fig, "a", 8, 14)
    profile_panel(fig, 105, 38, 500, 285,
                  [("H3K36me3 ", "#111111"), ("CUT&Tag", COLORS["ko"]), (" (Abcam)", "#111111")],
                  None, "H3K36me3 Norm. RRPM", (0, 280),
                  ["H3K36me3_WT", r"H3K36me3_$\it{Setd2}$ KO", "IgG_WT"],
                  [COLORS["wt"], COLORS["ko"], COLORS["igg"]])
    panel_letter(fig, "c", 650, 14)
    profile_panel(fig, 745, 38, 500, 285,
                  [("H3K36me3 ", "#111111"), ("CUT&Tag", COLORS["ko"]), (" (Active motif)", "#111111")],
                  None, "H3K36me3 Norm. RRPM", (0, 12000),
                  ["H3K36me3_WT", r"H3K36me3_$\it{Setd2}$ KO"],
                  [COLORS["wt"], COLORS["ko"]], kind="active")
    panel_letter(fig, "e", 1292, 14)
    profile_panel(fig, 1385, 38, 420, 285,
                  [("H3K36me3 ", "#111111"), ("N-ChIP-Rx", COLORS["ko"])],
                  None, "H3K36me3 Norm. RRPM", (0, 1.5),
                  ["H3K36me3_WT", r"H3K36me3_$\it{Setd2}$ KO", "IgG_WT"],
                  [COLORS["wt"], COLORS["ko"], COLORS["igg"]], kind="chiprx")
    # Heatmaps and second profile row.
    panel_b(fig)
    panel_letter(fig, "f", 1292, 398)
    profile_panel(fig, 1385, 430, 420, 285,
                  [("H3K36me3 ", "#111111"), ("X-ChIP-Rx", COLORS["ko"])],
                  None, "H3K36me3 Norm. RRPM", (0, 13),
                  ["H3K36me3_WT", r"H3K36me3_$\it{Setd2}$ KO", "IgG_WT"],
                  [COLORS["wt"], COLORS["ko"], COLORS["igg"]], kind="xchiprx")
    panel_d(fig)
    # Genome-browser block.
    panel_g(fig)
    # Workflow plus treatment profiles.
    workflow(fig)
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
    panel_letter(fig, "j", 1170, 1370)
    profile_panel(fig, 1210, 1450, 560, 300,
                  [("H3K36me3", COLORS["ko"])], None, "H3K36me3 reads density", (0, 12),
                  ["No treatment", "Flavopiridol", "THZ1", "High salt"],
                  [COLORS["no_treatment"], COLORS["flavopiridol"], COLORS["thz1"], COLORS["high_salt"]], kind="standard")
    ax_j = fig.axes[-1]
    for line in ax_j.lines:
        line.remove()
    basej = 1.0 + gaussian(xx, 0.0, 0.13, 9.8) + gaussian(xx, 3.2, 0.27, 0.9)
    for scale, label, color in zip([1.0, .58, .45, .10], ["No treatment", "Flavopiridol", "THZ1", "High salt"],
                                    [COLORS["no_treatment"], COLORS["flavopiridol"], COLORS["thz1"], COLORS["high_salt"]]):
        ax_j.plot(xx, 1.0 + scale * (basej - 1.0), color=color, lw=1.55, label=label)
    ax_j.legend(loc="upper right", fontsize=6.4, frameon=False, handlelength=2.2, borderpad=0.15)
    panel_k(fig)
    return fig


def main():
    fig = build_figure()
    fig.savefig(ROOT / "Fig1.pdf", dpi=600)
    fig.savefig(ROOT / "Fig1.svg", dpi=600)
    fig.savefig(ROOT / "Fig1.png", dpi=600)
    fig.savefig(ROOT / "Fig1.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(ROOT / "Fig1_preview.png", dpi=220)
    plt.close(fig)
    print("saved", ROOT / "Fig1.pdf")


if __name__ == "__main__":
    main()
