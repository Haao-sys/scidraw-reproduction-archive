"""Extract the reference's colored shapes and create explicitly synthetic data.

This script is an optional provenance/reconstruction step. Fig1.py consumes the
saved embedding_demo.npz and therefore does not depend on the reference image.
Run: python prepare_demo.py --reference PATH_TO_REFERENCE.jpg
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy import ndimage


CELL_TYPES = np.array([
    "Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocyte",
    "OPC", "Microglia", "Vascular",
])
GENES = np.array(["SLC17A7", "GAD1", "P2RY12", "AQP4", "PDGFRA", "MOBP"])
GENE_TYPES = np.array([0, 1, 5, 2, 4, 3])
VMAX = np.array([4.7, 5.2, 4.6, 5.5, 4.2, 5.0], dtype=np.float32)
PROPORTIONS = np.array([28.5, 13.0, 16.1, 30.6, 4.6, 5.8, 1.4]) / 100


def rgb(hex_color):
    return np.array([int(hex_color[i:i+2], 16) for i in (1, 3, 5)])


def extract_masks(reference: Path, palette: dict):
    image = np.asarray(Image.open(reference).convert("RGB"))
    if image.shape[:2] != (970, 1440):
        raise ValueError("Reference shape must be 1440 x 970 pixels for this extraction ROI.")
    yy, xx = np.mgrid[:image.shape[0], :image.shape[1]]
    roi = (xx >= 20) & (xx <= 455) & (yy >= 20) & (yy <= 431)
    targets = np.array([rgb(palette[t]) for t in CELL_TYPES], dtype=np.float32)
    distances = np.sqrt(((image.astype(np.float32)[:, :, None, :] - targets)**2).sum(axis=3))
    nearest = distances.argmin(axis=2)
    closest = distances.min(axis=2)
    masks, stats = [], []
    for i, name in enumerate(CELL_TYPES):
        # A tight RGB threshold rejects white background, black text and dashed
        # outlines. Components are filtered by area, not by largest-component
        # selection, so the multiple neuronal sub-islands remain independent.
        raw = roi & (nearest == i) & (closest <= 42)
        labels, n_labels = ndimage.label(raw, structure=np.ones((3, 3)))
        sizes = np.bincount(labels.ravel())
        accepted = np.flatnonzero(sizes >= 16)
        accepted = accepted[accepted != 0]
        clean = np.isin(labels, accepted)
        # Fill enclosed lettering and small compression holes while keeping
        # outer silhouettes and real gaps between independent islands.
        fill = ndimage.binary_fill_holes(clean)
        holes, _ = ndimage.label(fill & ~clean)
        hole_sizes = np.bincount(holes.ravel())
        small_holes = np.flatnonzero(hole_sizes <= 500)
        small_holes = small_holes[small_holes != 0]
        clean |= np.isin(holes, small_holes)
        ys, xs = np.where(clean)
        if not len(xs):
            raise ValueError(f"Empty segmentation for {name}")
        masks.append(clean)
        stats.append({
            "cell_type": str(name),
            "raw_mask_pixels": int(raw.sum()),
            "retained_mask_pixels": int(clean.sum()),
            "retained_component_count": int(len(accepted)),
            "retained_component_sizes": sorted([int(sizes[j]) for j in accepted], reverse=True),
            "bounds_xy": [int(xs.min()), int(ys.min()), int(xs.max()), int(ys.max())],
        })
    return image, masks, stats


def sample_shapes(masks, n_points, rng):
    counts = np.rint(PROPORTIONS * n_points).astype(int)
    counts[np.argmax(PROPORTIONS)] += n_points - counts.sum()
    xy_parts, types = [], []
    for i, (mask, count) in enumerate(zip(masks, counts)):
        ys, xs = np.where(mask)
        selected = rng.integers(0, len(xs), count)
        coordinates = np.column_stack([xs[selected], ys[selected]]).astype(np.float32)
        # Reference pixels are a sampled silhouette, not recovered cells.
        coordinates += rng.uniform(-0.48, 0.48, size=coordinates.shape).astype(np.float32)
        xy_parts.append(coordinates)
        types.append(np.full(count, i, dtype=np.int8))
    xy = np.concatenate(xy_parts)
    cell_type = np.concatenate(types)
    order = rng.permutation(len(xy))
    return xy[order], cell_type[order], counts


def create_expression(xy, cell_type, rng):
    """Continuous illustrative texture; no biological estimation is performed."""
    x, y = xy[:, 0], xy[:, 1]
    result = np.empty((len(xy), len(GENES)), dtype=np.float32)
    # The six fields resemble the source's marker feature maps in spatial
    # contrast, while all values are generated independently of source values.
    centers = [(320, 274), (238, 306), (127, 163), (208, 80), (344, 83), (95, 293)]
    scales = [(75, 105), (55, 100), (43, 52), (65, 62), (32, 38), (53, 92)]
    for j, target_type in enumerate(GENE_TYPES):
        cx, cy = centers[j]
        sx, sy = scales[j]
        gaussian = np.exp(-0.5 * (((x-cx)/sx)**2 + ((y-cy)/sy)**2))
        waves = (0.5 + 0.25*np.sin(x/18 + j*1.7) + 0.25*np.cos(y/26 - j*0.8))
        noise = rng.normal(0, 0.055, len(xy))
        background = 0.008 + 0.075*waves + rng.gamma(1.4, 0.013, len(xy))
        signal = 0.32 + 0.23*gaussian + 0.10*waves + noise
        if j == 5:
            signal += 0.13  # MOBP island is primarily yellow/orange in the reference.
        relative = np.where(cell_type == target_type, signal, background)
        # Weak signal in selected neuronal/astrocyte regions supplies the
        # reference-like blue/teal texture across all panels.
        relative += 0.065 * gaussian * (cell_type != target_type)
        if j == 0:
            relative += 0.12 * (cell_type == 1) * (0.4 + 0.6*waves)
        if j == 5:
            relative += 0.06 * (cell_type == 0) * waves
        relative = np.clip(relative, 0, 1)
        # A handful of local high values makes each color scale cover its
        # advertised range without flattening the main smooth texture.
        target_indices = np.flatnonzero(cell_type == target_type)
        peak = target_indices[np.argmax(gaussian[target_indices] + 0.12*waves[target_indices])]
        relative[peak] = 1.0
        result[:, j] = (VMAX[j] * relative).astype(np.float32)
    return result


def save_qa(image, masks, xy, cell_type, expression, palette, out_dir):
    fig, axs = plt.subplots(1, 3, figsize=(12, 4.8), dpi=160)
    axs[0].imshow(image)
    axs[0].set_title("Reference A crop")
    masked = np.ones_like(image) * 255
    for i, mask in enumerate(masks):
        masked[mask] = rgb(palette[CELL_TYPES[i]])
    axs[1].imshow(masked)
    axs[1].set_title("Color-mask extraction")
    for i, name in enumerate(CELL_TYPES):
        points = xy[cell_type == i]
        axs[2].scatter(points[:, 0], points[:, 1], s=0.18, c=palette[name], linewidths=0, rasterized=True)
    axs[2].set_title(f"{len(xy):,} synthetic demonstration points")
    for ax in axs:
        ax.set_xlim(10, 462)
        ax.set_ylim(440, 10)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.suptitle("Geometry QA only — synthetic data; original study values are not reconstructed", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_dir / "shape_QA.png", facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "source_data")
    parser.add_argument("--points", type=int, default=180000)
    args = parser.parse_args()
    style = json.loads((Path(__file__).parent / "style.json").read_text(encoding="utf-8"))
    seed = style["synthetic_seed"]
    rng = np.random.default_rng(seed)
    image, masks, stats = extract_masks(args.reference, style["palette"])
    xy, cell_type, counts = sample_shapes(masks, args.points, rng)
    expression = create_expression(xy, cell_type, rng)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output_dir / "embedding_demo.npz", xy=xy, cell_type=cell_type,
                        expression=expression, cell_types=CELL_TYPES, genes=GENES, vmax=VMAX)
    for stat, count in zip(stats, counts):
        stat["synthetic_point_count"] = int(count)
        stat["synthetic_proportion"] = float(count / len(xy))
    manifest = {
        "status": "synthetic demonstration only",
        "study_data_recovered": False,
        "source_image": "user-provided reference image",
        "source_image_size": [1440, 970],
        "geometry_source": "color-region segmentation of panel A; not recovered cell embeddings",
        "roi_xy": [20, 20, 455, 431],
        "coordinate_system": "original image pixels; positive y points downward",
        "random_seed": seed,
        "n_points": int(len(xy)),
        "color_distance_rgb_threshold": 42,
        "minimum_component_pixels": 16,
        "maximum_enclosed_hole_fill_pixels": 500,
        "jitter_pixels": 0.48,
        "sampling": "uniform mask-pixel sampling with replacement; counts follow reference class proportions",
        "expression": "synthetic spatial texture plus marker-specific type contrast; no statistical inference",
        "genes": GENES.tolist(),
        "gene_type_map": {str(gene): str(CELL_TYPES[k]) for gene, k in zip(GENES, GENE_TYPES)},
        "vmax": VMAX.tolist(),
        "xy_range": [[float(xy[:,0].min()), float(xy[:,0].max())],
                     [float(xy[:,1].min()), float(xy[:,1].max())]],
        "classes": stats,
        "known_geometry_limits": [
            "Enclosed source-lettering gaps up to 500 pixels are filled; obscured boundary contours remain approximate.",
            "Small components under 16 pixels are dropped to reject JPEG noise.",
            "Pixel silhouettes reproduce display aesthetics, not the scientific UMAP coordinates.",
        ],
    }
    (args.output_dir / "demo_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    save_qa(image, masks, xy, cell_type, expression, style["palette"], args.output_dir)
    print(json.dumps({"output": str(args.output_dir), "n_points": len(xy),
                      "class_counts": dict(zip(CELL_TYPES.tolist(), counts.tolist())),
                      "xy_range": manifest["xy_range"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
