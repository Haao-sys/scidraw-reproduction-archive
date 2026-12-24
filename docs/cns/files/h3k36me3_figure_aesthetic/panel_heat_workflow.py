"""Rebuild the heatmap and CUT&Tag workflow blocks of the H3K36me3 figure.

The module is deliberately independent of ``Fig1.py``.  The public entry points
``draw_b(fig)``, ``draw_d(fig)`` and ``draw_h(fig)`` use the 1371 x 1824 logical
pixel grid from the resized reference.  Heatmaps are reconstructed as numeric
matrices sampled from the reference interior (axes, titles and borders are
removed before sampling); the reference is never pasted as a screenshot.
"""

from __future__ import annotations

from pathlib import Path
from functools import lru_cache

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, FancyArrowPatch, Ellipse, PathPatch
from matplotlib.path import Path as MplPath
import numpy as np
from PIL import Image


ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "assets" / "reference.png"
W, H = 1371.0, 1824.0
# The requested final figure width is 183 mm.  The logical canvas is still
# expressed in pixels so coordinates remain directly comparable to the reference.
FIG_WIDTH_IN = 183.0 / 25.4
PX_TO_PT = 72.0 * FIG_WIDTH_IN / W

TEXT = "#111111"
RED = "#F13D43"
BLUE = "#2737C7"
GREEN = "#3E9D48"

BLUE_CMAP = LinearSegmentedColormap.from_list(
    "ref_blue",
    ["#f6fafc", "#e9f3f9", "#c5dfef", "#7fb1d3", "#3b77ad", "#16477e"],
    N=256,
)
EXPR_CMAP = LinearSegmentedColormap.from_list(
    "ref_expression",
    ["#2c3bb6", "#6577d1", "#ffffff", "#ed9bb0", "#c74970"],
    N=256,
)


def _bounds(x: float, y: float, w: float, h: float) -> list[float]:
    return [x / W, 1.0 - (y + h) / H, w / W, h / H]


def _ax_at(fig, x: float, y: float, w: float, h: float, *, zorder: int = 5):
    ax = fig.add_axes(_bounds(x, y, w, h), zorder=zorder)
    ax.set_facecolor("none")
    return ax


def _text(fig, x, y, txt, *, size=8.0, weight="normal", color=TEXT,
          ha="left", va="top", style="normal", rotation=0, zorder=30):
    return fig.text(x / W, 1 - y / H, txt, ha=ha, va=va,
                    fontsize=size * PX_TO_PT, fontweight=weight,
                    fontstyle=style, color=color, rotation=rotation,
                    zorder=zorder, family="Arial")


@lru_cache(maxsize=1)
def _reference_array() -> np.ndarray:
    """Return the 1371 x 1824 reference as RGB uint8 data."""
    if not REFERENCE.exists():
        raise FileNotFoundError(f"Reference figure not found: {REFERENCE}")
    return np.asarray(Image.open(REFERENCE).convert("RGB").resize(
        (int(W), int(H)), Image.Resampling.LANCZOS
    ))


def _sample_rgb(box, margin=2) -> np.ndarray:
    """Sample the interior of a reference box, excluding border pixels."""
    x, y, w, h = map(int, box)
    a = _reference_array()
    x0, x1 = max(0, x + margin), min(a.shape[1], x + w - margin)
    y0, y1 = max(0, y + margin), min(a.shape[0], y + h - margin)
    return a[y0:y1, x0:x1].copy()


def _blue_signal(rgb: np.ndarray) -> np.ndarray:
    """Convert sampled blue heatmap RGB pixels into a normalized scalar matrix."""
    f = rgb.astype(float) / 255.0
    # Darkness carries the signal in these heatmaps.  Combining luminance and
    # blue chroma suppresses grey antialiasing around the frame while retaining
    # the fine row-by-row texture of the source matrix.
    luminance = 0.2126 * f[..., 0] + 0.7152 * f[..., 1] + 0.0722 * f[..., 2]
    chroma = np.clip((f[..., 2] - f[..., 0]) * 0.75 + (f[..., 1] - f[..., 0]) * 0.18, 0, 1)
    raw = np.clip((1.0 - luminance) * 0.84 + chroma * 0.34, 0, 1)
    # Keep the very pale background close to zero and stretch the empirical
    # range so the dark source peaks remain visible after vector export.
    lo, hi = np.percentile(raw, [1.0, 99.5])
    return np.clip((raw - lo) / max(hi - lo, 1e-6), 0, 1)


def _expression_signal(rgb: np.ndarray) -> np.ndarray:
    """Convert the red/blue expression strip into a signed z-score-like matrix."""
    f = rgb.astype(float) / 255.0
    # Red-dominant pixels are positive, blue/purple pixels negative.
    score = (f[..., 0] - f[..., 2]) * 1.8 + (f[..., 0] - f[..., 1]) * 0.25
    lo, hi = np.percentile(score, [1.0, 99.0])
    return np.clip((score - lo) / max(hi - lo, 1e-6) * 2.0 - 1.0, -1, 1)


def _draw_image_matrix(ax, matrix, cmap, vmin=0, vmax=1):
    ax.imshow(matrix, origin="upper", aspect="auto", interpolation="nearest",
              cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xlim(-0.5, matrix.shape[1] - 0.5)
    ax.set_ylim(matrix.shape[0] - 0.5, -0.5)
    ax.set_axis_off()


def _outline(ax, lw=0.55):
    # A separate outline is used instead of axis spines so the sampled matrix
    # remains a clean image array and the outer black frame is vector geometry.
    for side in ("left", "right", "top", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color("#222222")
        ax.spines[side].set_linewidth(lw)
    ax.set_xticks([])
    ax.set_yticks([])


def _horizontal_gradient(fig, x, y, w, h, cmap, labels, *, vmin=0, vmax=1,
                        label_size=7.0):
    cax = _ax_at(fig, x, y, w, h, zorder=8)
    grad = np.linspace(vmin, vmax, 256, dtype=float)[None, :]
    cax.imshow(grad, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax,
               interpolation="nearest", extent=(vmin, vmax, 0, 1))
    cax.set_yticks([])
    cax.set_xticks(np.linspace(vmin, vmax, len(labels)))
    cax.set_xticklabels(labels, fontsize=label_size * PX_TO_PT, fontweight="bold")
    cax.tick_params(axis="x", length=1.4, width=0.4, pad=1.0)
    _outline(cax, lw=0.4)
    return cax


def _vertical_gradient(fig, x, y, w, h, cmap, labels):
    cax = _ax_at(fig, x, y, w, h, zorder=8)
    grad = np.linspace(1, 0, 256, dtype=float)[:, None]
    cax.imshow(grad, aspect="auto", cmap=cmap, vmin=0, vmax=1,
               interpolation="nearest", extent=(0, 1, 0, 1))
    cax.set_xticks([])
    cax.set_yticks(np.linspace(1, 0, len(labels)))
    cax.set_yticklabels(labels, fontsize=7.0 * PX_TO_PT, fontweight="bold")
    cax.tick_params(axis="y", length=1.4, width=0.4, pad=2.0)
    _outline(cax, lw=0.4)
    return cax


def _heatmap_box(fig, box, kind="blue", *, split_y=None, zorder=5):
    x, y, w, h = box
    rgb = _sample_rgb(box, margin=2)
    matrix = _blue_signal(rgb) if kind == "blue" else _expression_signal(rgb)
    cmap = BLUE_CMAP if kind == "blue" else EXPR_CMAP
    ax = _ax_at(fig, x, y, w, h, zorder=zorder)
    _draw_image_matrix(ax, matrix, cmap, -1 if kind != "blue" else 0, 1)
    _outline(ax)
    if split_y is not None:
        # split_y is in global reference pixels; keep it exact after resize.
        yy = (split_y - y) / max(h, 1) * matrix.shape[0] - 0.5
        ax.axhline(yy, color="white", lw=0.85, zorder=9)
    return ax


def _colored_title(fig, center_x, y, parts, size=9.0):
    # Matplotlib's figure-level text cannot mix colors in one string, so use a
    # small text pack whose total width is centered at the requested x position.
    widths = []
    for text, _color in parts:
        widths.append(max(1, len(text)) * size * 0.52)
    x = center_x - sum(widths) / 2.0
    for (text, color), width in zip(parts, widths):
        _text(fig, x, y, text, size=size, weight="bold", color=color,
              ha="left", va="top")
        x += width


def draw_b(fig):
    """Draw panel b: three sampled CUT&Tag heatmaps and a vertical colorbar."""
    _text(fig, 1.5, 276, "b", size=16, weight="bold")
    _colored_title(fig, 180, 270,
                   [("H3K36me3 ", TEXT), ("CUT&Tag", RED), (" (Abcam)", TEXT)], size=9.2)

    boxes = [(17, 312, 102, 242), (128, 312, 101, 242), (238, 312, 102, 242)]
    for box in boxes:
        _heatmap_box(fig, box, "blue")
    _vertical_gradient(fig, 348, 312, 10, 242, BLUE_CMAP, ["250", "200", "150", "100", "50"])
    _text(fig, 378, 433, "Norm. RRPM", size=8.2, weight="bold", rotation=90,
          ha="center", va="center")

    # Column labels are deliberately placed above the sampled matrix boxes,
    # matching the original's compact bold labels.
    _text(fig, 68, 294, "WT", size=9.0, weight="bold", ha="center")
    _text(fig, 178, 294, "Setd2 KO", size=9.0, weight="bold", style="italic", ha="center")
    _text(fig, 289, 294, "IgG WT", size=9.0, weight="bold", ha="center")
    # The reference only shows the genomic-position labels below the final heatmap.
    for xx, label, ha in [(238, "-5.0", "left"), (288, "TSS", "center"),
                          (316, "TES", "center"), (339, "5.0 Kb", "right")]:
        _text(fig, xx, 558, label, size=7.3, weight="bold", ha=ha)
    return boxes


def draw_d(fig):
    """Draw panel d: three chromatin heatmaps, expression strip and four bars."""
    _text(fig, 462, 270, "d", size=16, weight="bold")
    boxes = [(477, 287, 99, 218), (586, 287, 99, 218),
             (695, 287, 99, 218), (800, 287, 103, 218)]
    titles = [(526, "H3K27ac"), (635, "H3K27me3"), (744, "H3K9me3"), (851, "Expression")]
    for (box, (cx, title)) in zip(boxes, titles):
        _heatmap_box(fig, box, "expression" if title == "Expression" else "blue",
                     split_y=351 if title != "Expression" else 351)
        _text(fig, cx, 270, title, size=8.6, weight="bold", ha="center")

    _text(fig, 466, 320, "Cluster 1", size=8.0, weight="bold",
          rotation=90, ha="center", va="center")
    _text(fig, 466, 430, "Cluster 2", size=8.0, weight="bold",
          rotation=90, ha="center", va="center")

    _horizontal_gradient(fig, 477, 525, 99, 9, BLUE_CMAP, ["0", "8000", "16000"], vmax=1)
    _horizontal_gradient(fig, 586, 525, 99, 9, BLUE_CMAP, ["0", "1500", "3000"], vmax=1)
    _horizontal_gradient(fig, 695, 525, 99, 9, BLUE_CMAP, ["0", "1000", "2000"], vmax=1)
    _horizontal_gradient(fig, 800, 525, 103, 9, EXPR_CMAP, ["-1", "0", "1"], vmin=-1, vmax=1)
    _text(fig, 526, 557, "Norm. RRPM", size=7.8, weight="bold", ha="center")
    _text(fig, 635, 557, "Norm. RRPM", size=7.8, weight="bold", ha="center")
    _text(fig, 744, 557, "Norm. RRPM", size=7.8, weight="bold", ha="center")
    _text(fig, 851, 557, "Z score", size=7.8, weight="bold", ha="center")
    for xx, label, ha in [(695, "-5.0", "left"), (744, "TSS", "center"),
                          (772, "TES", "center"), (794, "5.0 Kb", "right")]:
        _text(fig, xx, 512, label, size=7.1, weight="bold", ha=ha)
    return boxes


def _arrow(ax, x0, y0, x1, y1, *, color="#111111", lw=1.35, scale=12):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=scale, lw=lw, color=color,
                                 shrinkA=0, shrinkB=0, zorder=20))


def _antibody(ax, x, y, color, scale=1.0):
    """Vector Y-shaped antibody icon, with two short arms and a central stem."""
    lw = 1.4 * scale
    ax.plot([x, x - 7 * scale, x - 10 * scale], [y, y - 8 * scale, y - 9 * scale],
            color=color, lw=lw, solid_capstyle="round", zorder=24)
    ax.plot([x, x + 7 * scale, x + 10 * scale], [y, y - 8 * scale, y - 9 * scale],
            color=color, lw=lw, solid_capstyle="round", zorder=24)
    ax.plot([x, x], [y, y + 11 * scale], color=color, lw=lw,
            solid_capstyle="round", zorder=24)
    ax.plot([x - 5 * scale, x + 5 * scale], [y + 5 * scale, y + 5 * scale],
            color=color, lw=lw * 0.55, zorder=24)


def _tn5_pa(ax, x, y):
    ax.add_patch(Ellipse((x - 7, y), 22, 17, facecolor="#75b5dc",
                         edgecolor="none", zorder=20))
    ax.add_patch(Ellipse((x + 8, y), 21, 17, facecolor="#89c1e0",
                         edgecolor="none", zorder=20))
    ax.text(x, y + 1, "Tn5", ha="center", va="center", fontsize=7.0 * PX_TO_PT,
            fontweight="bold", color="#113b65", zorder=25, family="Arial")
    # pA is a red protein/adapter mark with a tiny white linker.
    ax.add_patch(Circle((x + 28, y), 5.2, facecolor=RED, edgecolor="none", zorder=21))
    ax.add_patch(Circle((x + 37, y + 1), 4.0, facecolor=RED, edgecolor="none", zorder=21))
    ax.plot([x + 18, x + 28], [y - 1, y], color=RED, lw=1.1, zorder=22)
    ax.plot([x + 31, x + 40], [y - 2, y + 3], color=RED, lw=1.2, zorder=22)
    ax.text(x + 51, y, "pA", ha="left", va="center", fontsize=7.6 * PX_TO_PT,
            fontweight="bold", color=TEXT, zorder=25, family="Arial")


def draw_h(fig):
    """Draw panel h as vector cells, antibodies, arrows and treatment labels."""
    _text(fig, 1.5, 1032, "h", size=16, weight="bold")
    # A transparent full-canvas data axis keeps all icon coordinates in the same
    # logical pixels as the reference and avoids stacking/rounding drift.
    ax = fig.add_axes([0, 0, 1, 1], zorder=20, frameon=False)
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.set_axis_off()
    ax.patch.set_alpha(0)

    # Cell cluster (source positions from the resized reference).
    cells = [(76, 1049, 18, "#f5f5f5"), (95, 1042, 19, "#ffffff"),
             (111, 1057, 19, "#777777"), (60, 1069, 17, "#ffffff"),
             (88, 1071, 19, "#909090"), (108, 1077, 14, "#efefef")]
    for cx, cy, r, fc in cells:
        ax.add_patch(Circle((cx, cy), r, facecolor=fc, edgecolor="#151515",
                            lw=1.1, zorder=23))
    _arrow(ax, 87, 1090, 87, 1121, lw=1.3, scale=13)
    _text(fig, 130, 1137, "Lysis", size=7.8, weight="bold", va="center")

    # Lysed fragments.
    fragments = [(67, 1148, 12, "#707070"), (82, 1143, 13, "#8a8a8a"),
                 (98, 1147, 12, "#a1a1a1"), (113, 1144, 10, "#777777"),
                 (85, 1159, 11, "#8f8f8f")]
    for cx, cy, r, fc in fragments:
        ax.add_patch(Circle((cx, cy), r, facecolor=fc, edgecolor="#151515",
                            lw=1.0, zorder=23))
    _arrow(ax, 87, 1171, 87, 1198, lw=1.25, scale=12)

    _antibody(ax, 95, 1207, "#4b78c9", scale=0.75)
    _text(fig, 130, 1207, "1° Antibody", size=7.6, weight="bold", va="center")
    _arrow(ax, 87, 1219, 87, 1233, lw=1.15, scale=10)
    _antibody(ax, 95, 1242, RED, scale=0.75)
    _text(fig, 130, 1242, "2° Antibody", size=7.6, weight="bold", va="center")
    _arrow(ax, 87, 1254, 87, 1279, lw=1.25, scale=12)

    _tn5_pa(ax, 87, 1296)
    _arrow(ax, 87, 1310, 87, 1338, color=RED, lw=1.45, scale=13)
    _text(fig, 130, 1310, "Treatment", size=7.6, weight="bold", color=RED, va="center")
    _text(fig, 205, 1291, "Cdk inhibitor", size=7.0, weight="bold", color=RED, va="center")
    _text(fig, 205, 1310, "High salt", size=7.0, weight="bold", color=RED, va="center")
    _arrow(ax, 87, 1341, 87, 1365, lw=1.25, scale=12)
    _text(fig, 87, 1374, "Tagmentation", size=7.6, weight="bold", ha="center", va="center")
    _text(fig, 87, 1402, "Library construction", size=7.5, weight="bold", ha="center", va="center")
    return ax


def _preview(path=None):
    """Create a local QA preview when this module is run directly."""
    mpl.rcParams.update({"font.family": "Arial", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_WIDTH_IN * H / W), dpi=190, facecolor="white")
    draw_b(fig)
    draw_d(fig)
    draw_h(fig)
    out = Path(path) if path else ROOT / "_panel_heat_workflow_preview.png"
    fig.savefig(out, dpi=190, facecolor="white")
    plt.close(fig)
    return out


if __name__ == "__main__":
    print(_preview())

