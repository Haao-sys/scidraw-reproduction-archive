"""Deterministic synthetic single-cell data for a Scanpy-style figure template.

The ``umap1`` and ``umap2`` fields contain two-dimensional synthetic
coordinates designed for a plotting demonstration. No UMAP algorithm is run,
and none of the values are observations, biological findings, or benchmark data.
Each group has eight independently simulated samples. Gene values are synthetic
non-negative, log1p-like expression with spatial hotspots and dropout zeros.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


DEFAULT_SEED = 73
GROUPS = ("sc", "om", "pv")
LYMPHOID_CLUSTERS = tuple(f"lyC{i}" for i in range(11))
MYELOID_CLUSTERS = tuple(f"myC{i}" for i in range(16))

# A cluster follows several curved, overlapping arms. Each arm has a variable
# width along its course. This makes irregular, locally continuous islands.
_LY_SHAPES = [
    ([((-0.64, 0.36), (-0.67, 1.24), (-0.27, 2.02), (0.17, 1.56)),
      ((-0.52, 0.67), (0.12, 1.07), (0.25, 1.67))], [0.25, 0.31]),
    ([((-1.02, -0.15), (-0.60, -0.28), (-0.26, -0.61), (-0.18, -1.09)),
      ((-0.82, 0.17), (-0.43, 0.09), (-0.09, -0.53))], [0.24, 0.24]),
    ([((0.10, -0.31), (0.45, -0.75), (0.60, -1.35), (0.43, -1.95)),
      ((0.01, -0.52), (0.76, -0.71), (1.03, -1.18))], [0.21, 0.18]),
    ([((0.60, -1.57), (1.20, -1.74), (1.48, -1.17), (1.71, -0.70)),
      ((0.92, -1.16), (1.39, -1.01), (1.67, -0.55))], [0.27, 0.23]),
    ([((-1.47, -0.38), (-1.34, -0.80), (-0.85, -0.94)),
      ((-1.17, -0.02), (-1.15, -0.38), (-0.77, -0.68))], [0.23, 0.20]),
    ([((1.15, 0.10), (1.53, -0.17), (1.77, -0.48), (1.51, -0.79)),
      ((1.20, 0.24), (1.76, 0.04), (1.93, -0.28))], [0.22, 0.21]),
    ([((1.12, 1.31), (1.53, 1.10), (1.77, 0.73), (1.77, 0.35)),
      ((0.98, 0.72), (1.48, 0.67), (1.89, 0.46))], [0.21, 0.22]),
    ([((0.13, 1.02), (0.46, 0.79), (0.55, 0.41), (0.79, 0.12)),
      ((0.24, 0.64), (0.15, 0.22), (0.56, -0.10))], [0.23, 0.24]),
    ([((-1.07, 0.38), (-1.23, 0.85), (-0.98, 1.30), (-0.75, 1.67)),
      ((-1.29, 0.51), (-1.06, 0.76), (-0.96, 1.02))], [0.14, 0.13]),
    ([((0.79, 1.17), (0.84, 1.64), (0.88, 2.01), (1.06, 1.79)),
      ((0.75, 0.73), (0.97, 1.22), (1.03, 1.85))], [0.12, 0.11]),
    ([((-0.40, -1.33), (-0.20, -1.62), (-0.33, -1.77), (0.02, -1.69)),
      ((-0.30, -1.05), (-0.25, -1.37), (-0.11, -1.48))], [0.10, 0.09]),
]

_MY_SHAPES = [
    ([((-1.39, 0.46), (-1.27, 1.18), (-0.66, 1.53), (-0.25, 1.13)),
      ((-1.23, 0.29), (-0.73, 0.39), (-0.36, 0.90)),
      ((-1.07, 0.92), (-0.87, 0.58), (-0.54, 0.21))], [0.29, 0.29, 0.22]),
    ([((-1.34, -0.05), (-1.06, 0.37), (-0.55, 0.21), (-0.19, 0.54)),
      ((-1.08, 0.75), (-0.72, 0.79), (-0.33, 0.65))], [0.25, 0.23]),
    ([((0.67, 0.54), (1.19, 0.90), (1.55, 0.80), (1.49, 0.16)),
      ((0.87, -0.04), (1.19, 0.27), (1.56, 0.60))], [0.22, 0.26]),
    ([((0.76, -0.44), (1.03, -0.58), (1.46, -0.53), (1.70, -0.67)),
      ((0.68, -0.12), (1.01, -0.41), (1.41, -0.79))], [0.18, 0.22]),
    ([((-0.96, -0.30), (-0.63, -0.44), (-0.29, -0.12), (-0.26, 0.37)),
      ((-0.82, 0.11), (-0.57, 0.03), (-0.33, 0.23))], [0.25, 0.23]),
    ([((0.34, -1.02), (0.77, -1.30), (1.22, -1.58), (1.03, -1.77)),
      ((0.67, -0.61), (0.73, -1.04), (1.14, -1.47))], [0.22, 0.23]),
    ([((-0.36, -0.80), (0.02, -0.92), (0.51, -0.84), (0.75, -1.06)),
      ((-0.26, -1.14), (0.09, -1.22), (0.42, -1.04))], [0.16, 0.15]),
    ([((-0.53, 1.44), (-0.15, 1.31), (0.19, 0.98), (0.30, 0.63)),
      ((-0.19, 1.37), (0.12, 1.17), (0.22, 0.96))], [0.16, 0.14]),
    ([((-0.49, -1.35), (-0.30, -1.60), (-0.60, -1.86), (-0.39, -2.07)),
      ((-0.33, -1.64), (-0.12, -1.80), (-0.03, -1.98))], [0.11, 0.12]),
    ([((-1.03, -0.69), (-1.07, -1.00), (-0.90, -1.16), (-0.76, -0.97)),
      ((-0.98, -0.99), (-0.81, -1.14), (-0.52, -1.25))], [0.11, 0.10]),
    ([((0.61, 1.49), (0.81, 1.35), (0.76, 1.14), (0.53, 0.83)),
      ((0.82, 1.54), (0.94, 1.46), (0.77, 1.08))], [0.11, 0.11]),
    ([((-0.20, 0.55), (-0.07, 0.20), (0.14, 0.04), (0.11, -0.20)),
      ((-0.20, 0.48), (-0.27, 0.25), (-0.08, 0.07))], [0.11, 0.10]),
    ([((-0.16, -1.75), (0.15, -1.84), (0.12, -2.10), (0.31, -2.05)),
      ((-0.05, -1.98), (0.05, -2.03), (0.23, -2.17))], [0.11, 0.10]),
    ([((-1.14, -1.18), (-1.22, -1.35), (-1.09, -1.50)),
      ((-1.03, -1.16), (-1.20, -1.20), (-1.32, -1.36))], [0.10, 0.09]),
    ([((1.19, -1.25), (1.42, -1.29), (1.52, -1.12)),
      ((1.19, -1.27), (1.21, -1.05), (1.40, -1.16))], [0.09, 0.11]),
    ([((0.07, -0.43), (0.30, -0.39), (0.48, -0.24)),
      ((0.20, -0.45), (0.40, -0.34), (0.52, -0.37))], [0.09, 0.08]),
]

# Approximate visual contrasts of the reference, never estimated biology.
_LY_PROPORTIONS = np.array([
    [0.12, 0.13, 0.14, 0.15, 0.10, 0.09, 0.08, 0.05, 0.05, 0.055, 0.035],
    [0.29, 0.16, 0.12, 0.01, 0.095, 0.075, 0.06, 0.12, 0.035, 0.02, 0.015],
    [0.53, 0.035, 0.005, 0.012, 0.007, 0.003, 0.08, 0.22, 0.071, 0.021, 0.016],
])
_MY_PROPORTIONS = np.array([
    [0.23, 0.13, 0.16, 0.14, 0.065, 0.09, 0.016, 0.017,
     0.012, 0.009, 0.048, 0.012, 0.03, 0.012, 0.027, 0.014],
    [0.12, 0.09, 0.13, 0.06, 0.06, 0.05, 0.13, 0.12,
     0.05, 0.022, 0.017, 0.014, 0.05, 0.06, 0.012, 0.015],
    [0.04, 0.36, 0.008, 0.02, 0.26, 0.05, 0.014, 0.013,
     0.07, 0.16, 0.012, 0.008, 0.004, 0.005, 0.004, 0.008],
])

# Each feature lists (hotspot center x/y, x/y spread, amplitude), plus cluster
# enrichments. Hotspots maintain variation within a cluster and smooth changes
# through adjoining clusters. Spread is a standard deviation in coordinate units.
_LY_FEATURES = {
    "CCR7": ([(-1.15, -0.55, .35, .48, 2.8), (-.89, .81, .21, .45, 1.1)], {4: .7, 8: .4}),
    "STAT4": ([(-.71, 1.17, .48, .52, 2.5), (-.60, -.27, .37, .40, 1.6)], {0: .2, 1: .4, 8: .4}),
    "IFNG": ([(.40, -.79, .42, .39, 3.5), (.76, -.98, .24, .45, 1.3)], {2: .5, 5: .25}),
    "GZMB": ([(1.55, -.27, .44, .53, 2.2), (1.37, -1.24, .42, .52, 3.5)], {3: .5, 5: .6, 9: .4}),
    "IL2RA": ([(-.92, .47, .32, .41, 1.9), (-.32, 1.11, .35, .52, 1.1)], {1: .3, 8: .6}),
    "CD4": ([(-.74, .65, .65, .90, 2.2), (-.72, -.53, .49, .65, 1.5)], {0: .5, 1: .5, 4: .6, 8: .5, 10: .6}),
    "CD8A": ([(.92, -1.05, .66, .55, 3.0)], {2: .6, 3: .8}),
    "CD69": ([(-.41, -.40, .35, .47, 2.1), (-.23, -1.59, .23, .23, 2.5)], {1: .7, 10: .8}),
}
_MY_FEATURES = {
    "MRC1": ([(-1.07, .66, .56, .67, 3.2), (-.96, -1.10, .46, .50, 2.3)], {0: .5, 9: .5, 13: .5}),
    "ITGAX": ([(.17, -.85, .56, .38, 2.5), (.99, .40, .50, .54, 1.5)], {6: .7, 2: .3}),
    "FCGR3A": ([(.93, -1.47, .44, .36, 3.1), (-.16, .32, .30, .33, 1.3)], {5: .8, 11: .2}),
    "CD9": ([(1.42, .73, .38, .45, 3.4), (.16, -.91, .40, .40, 1.8)], {2: .7, 6: .3}),
    "CD1C": ([(1.24, -.60, .38, .27, 4.0)], {3: .8}),
    "CALD1": ([(-.39, -1.67, .23, .31, 3.5), (-.27, -1.99, .19, .18, 1.3)], {8: .65}),
    "TIMP1": ([(-.27, -1.84, .37, .37, 3.4), (.14, -1.34, .29, .38, 1.3)], {8: .6, 12: .3}),
    "C3": ([(.15, -2.02, .28, .29, 3.7), (.06, -.57, .36, .41, 1.2)], {12: .8, 15: .4}),
    "ACACB": ([(.16, -2.08, .28, .25, 3.7), (.38, -1.60, .25, .39, 1.0)], {12: .9}),
}


def _curved_arm(t: np.ndarray, points: np.ndarray) -> np.ndarray:
    """Evaluate a Catmull-Rom path, including its end points."""
    extended = np.vstack([points[0], points, points[-1]])
    pos = np.clip(t, 0, 1) * (len(points) - 1)
    segment = np.minimum(pos.astype(int), len(points) - 2)
    u = (pos - segment)[:, None]
    p0, p1 = extended[segment], extended[segment + 1]
    p2, p3 = extended[segment + 2], extended[segment + 3]
    return 0.5 * (
        2 * p1 + (-p0 + p2) * u
        + (2 * p0 - 5 * p1 + 4 * p2 - p3) * u**2
        + (-p0 + 3 * p1 - 3 * p2 + p3) * u**3
    )


def _organic_coordinates(rng, n, shapes):
    paths, widths = shapes
    which = rng.choice(len(paths), n)
    xy = np.empty((n, 2), dtype=float)
    for arm, (points, base_width) in enumerate(zip(paths, widths)):
        mask = which == arm
        count = int(mask.sum())
        t = rng.beta(1.35, 1.35, count)
        center = _curved_arm(t, np.asarray(points, dtype=float))
        # Lumpy local density, tapering tips, and several very fine branches.
        width = base_width * (
            .55 + .50 * np.sin(np.pi * t)
            + .16 * np.sin(5 * np.pi * t + arm * .8)
        )
        offset = rng.normal(size=(count, 2))
        radius = np.linalg.norm(offset, axis=1)
        offset *= np.minimum(1., 2.20 / np.maximum(radius, 1e-12))[:, None]
        offset[:, 1] *= .88
        xy[mask] = center + offset * width[:, None]
    # Shared gentle distortion retains proximity while breaking smooth ovals.
    x, y = xy[:, 0].copy(), xy[:, 1].copy()
    xy[:, 0] += .058 * np.sin(4.0 * y) + .032 * np.sin(10.0 * y + 3.0 * x)
    xy[:, 1] += .055 * np.sin(4.5 * x) + .022 * np.sin(12.0 * x + 4.0 * y)
    return xy


def _make_population(rng, population, n_cells, cluster_names, shapes, proportions, features):
    proportions = proportions / proportions.sum(axis=1, keepdims=True)
    # Split each group's cell budget among independent samples, retaining every
    # sample even in a sparse population. These are cell counts, not score data.
    group_budgets = np.full(len(GROUPS), n_cells // len(GROUPS))
    group_budgets[:n_cells % len(GROUPS)] += 1
    records = []
    for group, group_budget, base in zip(GROUPS, group_budgets, proportions):
        sample_budget = rng.multinomial(group_budget, rng.dirichlet(np.full(8, 55.0)))
        for sample, budget in enumerate(sample_budget, start=1):
            composition = rng.dirichlet(base * 210.0 + .35)
            cluster_ids = rng.choice(len(cluster_names), size=budget, p=composition)
            records.append(pd.DataFrame({
                "_cluster_id": cluster_ids,
                "cluster": np.asarray(cluster_names)[cluster_ids],
                "group": group,
                "sample_id": f"demo_{group}_{sample:02d}",
            }))
    frame = pd.concat(records, ignore_index=True)
    xy = np.empty((n_cells, 2), dtype=float)
    cluster_ids = frame.pop("_cluster_id").to_numpy()
    for i, shape in enumerate(shapes):
        mask = cluster_ids == i
        xy[mask] = _organic_coordinates(rng, int(mask.sum()), shape)
    frame.insert(0, "cell_id", [f"demo_{population}_{i:05d}" for i in range(n_cells)])
    frame.insert(1, "umap1", xy[:, 0])
    frame.insert(2, "umap2", xy[:, 1])
    frame["cluster"] = pd.Categorical(frame["cluster"], categories=cluster_names, ordered=True)
    frame["group"] = pd.Categorical(frame["group"], categories=GROUPS, ordered=True)
    sample_codes = pd.factorize(frame["sample_id"], sort=True)[0]
    for gene, (hotspots, enrichments) in features.items():
        mean = np.full(n_cells, .045)
        for cx, cy, sx, sy, amplitude in hotspots:
            distance = ((xy[:, 0] - cx) / sx)**2 + ((xy[:, 1] - cy) / sy)**2
            mean += amplitude * np.exp(-.5 * distance)
        for cluster, amplitude in enrichments.items():
            mean += amplitude * (cluster_ids == cluster)
        # Independent modest sample effects, variable counts, log1p transform,
        # and zeros. Sample effects do not encode a biological conclusion.
        sample_effect = rng.lognormal(0, .12, 24)
        mean *= sample_effect[sample_codes]
        raw = rng.gamma(shape=1.35, scale=mean / 1.35)
        expressed = np.log1p(raw * 3.0)
        dropout_probability = .16 + .72 * np.exp(-1.05 * mean)
        expressed[rng.random(n_cells) < dropout_probability] = 0.0
        frame[gene] = expressed.astype(np.float32)
    # Shuffle deterministic row order so plotting does not systematically place
    # the last sample over every other sample within the same cluster.
    frame = frame.iloc[rng.permutation(n_cells)].reset_index(drop=True)
    frame.attrs.update({
        "data_kind": "synthetic_demo",
        "coordinate_method": "two-dimensional synthetic coordinates; no UMAP algorithm",
        "samples_per_group": 8,
        "expression_scale": "synthetic non-negative log1p-like values with dropout zeros",
    })
    return frame


def make_demo_data(seed: int = DEFAULT_SEED) -> dict[str, pd.DataFrame]:
    """Return synthetic lymphoid (8500 cells) and myeloid (10500 cells) tables.

    Data are repeatable for a fixed seed. ``umap1``/``umap2`` are synthetic
    coordinates, not UMAP embeddings calculated from an expression matrix.
    ``cluster`` and ``group`` are ordered categoricals; CSV exports retain the
    same literal labels. Eight sample IDs occur in each of sc, om, and pv, and
    represent the same 24 demo samples across the two cell populations.
    """
    rng = np.random.default_rng(seed)
    tables = {
        "lymphoid": _make_population(rng, "ly", 8500, LYMPHOID_CLUSTERS,
                                    _LY_SHAPES, _LY_PROPORTIONS, _LY_FEATURES),
        "myeloid": _make_population(rng, "my", 10500, MYELOID_CLUSTERS,
                                   _MY_SHAPES, _MY_PROPORTIONS, _MY_FEATURES),
    }
    for table in tables.values():
        table.attrs["seed"] = int(seed)
    return tables


def save_demo_data(directory: str | Path, seed: int = DEFAULT_SEED) -> dict[str, Path]:
    """Write the two CSVs plus a manifest that explicitly labels all data synthetic."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = {}
    tables = make_demo_data(seed)
    for name, table in tables.items():
        path = directory / f"cells_{name}.csv"
        table.to_csv(path, index=False, float_format="%.7g", encoding="utf-8")
        paths[name] = path
    manifest = {
        "data_kind": "synthetic_demo",
        "warning": "All coordinates, clusters, samples, and expression values are simulated. Do not interpret as biological results.",
        "seed": int(seed),
        "coordinate_method": "two-dimensional synthetic coordinates; no UMAP algorithm",
        "cell_counts": {name: len(table) for name, table in tables.items()},
        "groups": list(GROUPS),
        "samples_per_group": 8,
        "shared_sample_ids_across_populations": True,
        "files": {name: path.name for name, path in paths.items()},
        "cluster_order": {"lymphoid": list(LYMPHOID_CLUSTERS), "myeloid": list(MYELOID_CLUSTERS)},
        "gene_columns": {"lymphoid": list(_LY_FEATURES), "myeloid": list(_MY_FEATURES)},
        "expression_scale": "synthetic non-negative log1p-like values with dropout zeros",
    }
    manifest_path = directory / "demo_manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    paths["manifest"] = manifest_path
    return paths
