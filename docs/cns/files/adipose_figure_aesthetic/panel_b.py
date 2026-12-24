"""Editable network panel for a figure-aesthetic demonstration.

Node positions, sizes, colours, and graph connections are synthetic.  The
geometry is deliberately clustered to reproduce the visual language of a
subcluster network, without making a biological or statistical claim.
"""

from __future__ import annotations

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import to_hex
from matplotlib.patches import Rectangle


FAMILY_SHADES = {
    "adipocytes": ["#f3e3f5", "#dfc3e9", "#cba4de", "#b181ce"],
    "immune": ["#d6e8f6", "#9fc3d9", "#568caa", "#1a587c"],
    "vascular": ["#c4f4d0", "#9bdfb3", "#68b68d", "#3e9969"],
    "FAPs": ["#f4e65c", "#f4c348", "#ed8c2f", "#e85518"],
}


def _shades(palette):
    """Accept a shared palette while retaining four-tone family ramps."""
    resolved = {name: list(values) for name, values in FAMILY_SHADES.items()}
    if isinstance(palette, dict):
        for name in resolved:
            value = palette.get(name)
            if isinstance(value, (list, tuple)) and len(value) == 4:
                resolved[name] = [to_hex(colour) for colour in value]
    return resolved


def _network_data(shades):
    rng = np.random.default_rng(1047)
    # (family, count, x centre, y centre, x spread, y spread).  These overlapping
    # pockets produce lobes, bridges, and an irregular occupied outline.
    pockets = [
        ("vascular", 22, 0.23, 0.77, 0.072, 0.075),
        ("vascular", 13, 0.33, 0.60, 0.075, 0.083),
        ("vascular", 17, 0.54, 0.44, 0.078, 0.072),
        ("vascular", 11, 0.65, 0.31, 0.070, 0.059),
        ("vascular", 5, 0.80, 0.23, 0.048, 0.050),
        ("immune", 18, 0.14, 0.48, 0.058, 0.060),
        ("immune", 9, 0.24, 0.37, 0.075, 0.054),
        ("immune", 19, 0.39, 0.13, 0.055, 0.040),
        ("immune", 17, 0.51, 0.14, 0.051, 0.064),
        ("immune", 12, 0.48, 0.39, 0.066, 0.063),
        ("adipocytes", 9, 0.48, 0.89, 0.028, 0.035),
        ("adipocytes", 9, 0.50, 0.71, 0.028, 0.065),
        ("adipocytes", 14, 0.54, 0.54, 0.040, 0.073),
        ("FAPs", 16, 0.84, 0.82, 0.064, 0.066),
        ("FAPs", 15, 0.68, 0.75, 0.063, 0.067),
        ("FAPs", 15, 0.82, 0.66, 0.070, 0.057),
        ("FAPs", 13, 0.67, 0.51, 0.057, 0.072),
        ("FAPs", 15, 0.99, 0.45, 0.047, 0.051),
        ("FAPs", 10, 0.94, 0.29, 0.055, 0.047),
        ("FAPs", 11, 0.85, 0.13, 0.040, 0.046),
    ]
    points, families, groups = [], [], []
    for group, (family, count, cx, cy, sx, sy) in enumerate(pockets):
        local = rng.normal(size=(count, 2))
        # A mild correlated tilt keeps each pocket from looking like a disc.
        local[:, 1] += 0.18 * local[:, 0]
        points.extend(local * [sx, sy] + [cx, cy])
        families.extend([family] * count)
        groups.extend([group] * count)
    points = np.asarray(points)
    points[:, 0] = np.clip(points[:, 0], 0.055, 1.045)
    points[:, 1] = np.clip(points[:, 1], 0.045, 0.950)

    # Prominent large bubbles match the reference's visual landmarks.
    landmarks = {
        0: (0.13, 0.86, 245.0, 0),
        1: (0.24, 0.82, 360.0, 0),
        68: (0.073, 0.48, 360.0, 0),
        69: (0.14, 0.42, 255.0, 1),
        143: (0.49, 0.92, 52.0, 3),
        146: (0.52, 0.845, 145.0, 1),
        175: (0.85, 0.88, 310.0, 2),
        177: (0.93, 0.82, 270.0, 0),
        206: (0.83, 0.69, 355.0, 0),
        222: (0.68, 0.51, 340.0, 0),
        231: (0.85, 0.57, 350.0, 0),
        250: (0.95, 0.35, 330.0, 0),
    }
    area = np.clip(rng.lognormal(4.15, 0.59, len(points)), 21, 260)
    tone = rng.integers(0, 4, len(points))
    for idx, (x, y, size, colour_index) in landmarks.items():
        points[idx] = [x, y]
        area[idx] = size
        tone[idx] = colour_index
    area *= 1.7
    colours = [shades[name][int(t)] for name, t in zip(families, tone)]

    delta = points[:, None, :] - points[None, :, :]
    distance = np.sqrt(np.sum(delta * delta, axis=-1))
    np.fill_diagonal(distance, np.inf)
    nearest = np.argsort(distance, axis=1)[:, :3]
    edges = set()
    for idx, neighbors in enumerate(nearest):
        for other in neighbors:
            edges.add(tuple(sorted((idx, int(other)))))
    # Add moderate criss-cross connections and several longer links.  They
    # share the same visual encoding, while preserving visible white spaces.
    candidates = np.argwhere(
        (distance > 0.12) & (distance < 0.30)
        & (np.arange(len(points))[:, None] < np.arange(len(points))[None, :])
    )
    chosen = rng.choice(len(candidates), size=75, replace=False)
    for index in chosen:
        edges.add(tuple(map(int, candidates[index])))
    for first, second in [(3, 75), (12, 150), (40, 110), (53, 245),
                          (72, 120), (86, 204), (124, 249), (152, 190),
                          (156, 219), (203, 245), (221, 260)]:
        edges.add(tuple(sorted((first, second))))
    edges = sorted(edges)
    records = [
        {"id": idx, "x": float(x), "y": float(y), "area": float(size),
         "colour": colour, "color": colour, "family": family,
         "pocket": int(group)}
        for idx, ((x, y), size, colour, family, group) in enumerate(
            zip(points, area, colours, families, groups)
        )
    ]
    return points, area, colours, records, edges


def draw_panel_b(fig, palette):
    """Draw panel b and return its axes and serialisable example data."""
    shades = _shades(palette)
    points, area, colours, records, edges = _network_data(shades)
    region = [0.039, 0.320, 0.398, 0.273]
    ax = fig.add_axes(region, label="b_network")
    x_span = (region[2] * fig.get_figwidth()) / (
        region[3] * fig.get_figheight()
    )
    # Both dimensions use equal physical scale, and the axes frame remains at
    # the specified figure coordinates.
    ax.set_xlim(0, x_span)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylabel("classification of subclusters", fontsize=11.5, labelpad=5)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
        spine.set_color("#242424")
    segments = [[points[first], points[second]] for first, second in edges]
    ax.add_collection(LineCollection(
        segments, colors="#a6a6a6", linewidths=0.70, alpha=0.57,
        zorder=1, capstyle="round",
    ))
    # Large nodes are drawn first, so small subclusters remain visible.
    order = np.argsort(area)[::-1]
    ax.scatter(
        points[order, 0], points[order, 1], s=area[order],
        c=np.asarray(colours)[order], edgecolors="#9a9a9a", linewidths=0.30,
        alpha=1.0, zorder=2, clip_on=True,
    )
    axes = [ax]
    positions = [0.059, 0.160, 0.260, 0.360]
    for left, (name, ramp) in zip(positions, shades.items()):
        legend_ax = fig.add_axes(
            [left, 0.294, 0.057, 0.0105], label=f"b_legend_{name}"
        )
        for idx, colour in enumerate(ramp):
            legend_ax.add_patch(Rectangle(
                (idx / 4, 0), 0.25, 1, facecolor=colour, edgecolor="none"
            ))
        legend_ax.add_patch(Rectangle(
            (0, 0), 1, 1, facecolor="none", edgecolor="#8a8a8a",
            linewidth=0.45, clip_on=False,
        ))
        legend_ax.set_xlim(0, 1)
        legend_ax.set_ylim(0, 1)
        legend_ax.set_axis_off()
        fig.text(
            left + 0.0285, 0.289, name, ha="center", va="top",
            fontsize=10.5,
        )
        axes.append(legend_ax)
    return axes, {
        "description": "Synthetic example subcluster network for aesthetic reconstruction.",
        "seed": 1047, "nodes": records,
        "edges": [[int(a), int(b)] for a, b in edges],
        "family_colours": shades,
    }
