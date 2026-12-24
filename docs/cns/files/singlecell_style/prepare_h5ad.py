#!/usr/bin/env python3
"""Export an already processed AnnData object for the figure template.

This adapter does not calculate UMAP, normalize expression, identify lineages,
annotate clusters, or generate scores. The chosen expression matrix is assumed
to contain normalized, log-transformed expression suitable for feature plots.
That assumption is recorded, not verified, in real_manifest.json.

Example (run from the singlecell_style directory):

    python prepare_h5ad.py --input processed.h5ad --lineage-key lineage \
        --lymphoid-values Lymphoid --myeloid-values Myeloid \
        --cluster-key subtype --group-key condition --sample-key sample_id

After successful export, set data_mode to "csv" and data_dir to "data_real" in
the existing settings.json. The script never creates or changes settings.json.
Only the adapter needs anndata; Scanpy is not required to export an existing
.h5ad file. Install a missing reader with: python -m pip install anndata
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any


LYMPHOID_GENES = ("CCR7", "STAT4", "IFNG", "GZMB", "IL2RA")
MYELOID_GENES = ("MRC1", "ITGAX", "FCGR3A", "CD9", "CD1C", "CALD1", "TIMP1", "C3", "ACACB")
BASE_COLUMNS = ("cell_id", "umap1", "umap2", "cluster", "group", "sample_id")


class InputError(ValueError):
    """An input cannot be exported without inventing or losing information."""


def comma_list(value: str) -> list[str]:
    """Read exact category/gene labels, stripping surrounding whitespace."""
    entries = [entry.strip() for entry in value.split(",")]
    if not entries or any(not entry for entry in entries):
        raise argparse.ArgumentTypeError("Use nonempty labels separated by commas.")
    if len(entries) != len(set(entries)):
        raise argparse.ArgumentTypeError("Labels must not repeat within a list.")
    return entries


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Export existing X_umap, annotations and expression from .h5ad; no analysis is performed.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, type=Path, help="Already processed .h5ad file")
    parser.add_argument("--lineage-key", required=True, help="obs column containing broad cell lineages")
    parser.add_argument("--lymphoid-values", required=True, type=comma_list, help="Exact lymphoid labels in lineage-key, separated by commas")
    parser.add_argument("--myeloid-values", required=True, type=comma_list, help="Exact myeloid labels in lineage-key, separated by commas")
    parser.add_argument("--cluster-key", required=True, help="obs column containing existing subtype labels")
    parser.add_argument("--group-key", required=True, help="obs column containing conditions / groups")
    parser.add_argument("--sample-key", required=True, help="obs column containing biological sample identifiers")
    parser.add_argument("--output", type=Path, default=Path("data_real"), help="Directory for both CSV files and manifest")
    parser.add_argument("--expression-source", choices=("X", "raw", "layer"), default="X", help="Expression matrix to read; it must already be normalized and log-transformed")
    parser.add_argument("--layer", help="Required layer name if expression-source is layer")
    parser.add_argument("--lymphoid-genes", type=comma_list, default=list(LYMPHOID_GENES), help="Feature genes; exact var_names, separated by commas")
    parser.add_argument("--myeloid-genes", type=comma_list, default=list(MYELOID_GENES), help="Feature genes; exact var_names, separated by commas")
    return parser


def _valid_index(index: Any, description: str) -> list[str]:
    if not index.is_unique:
        raise InputError(f"{description} must be unique. Resolve duplicate identifiers before exporting.")
    labels = list(index)
    if any(not isinstance(label, str) or not label.strip() for label in labels):
        raise InputError(f"{description} must contain nonempty string identifiers.")
    return labels


def _obs_labels(adata: Any, key: str, rows: Any, description: str) -> list[str]:
    series = adata.obs[key].iloc[rows]
    if bool(series.isna().any()):
        raise InputError(f"Selected cells have missing {description} in obs[{key!r}].")
    labels = [str(value) for value in series.tolist()]
    if any(not label.strip() for label in labels):
        raise InputError(f"Selected cells have empty {description} in obs[{key!r}].")
    # Avoid merging distinct metadata values when CSV serializes them as text.
    original_unique_count = int(series.nunique())
    if len(set(labels)) != original_unique_count:
        raise InputError(f"Distinct values in obs[{key!r}] collapse to the same string label.")
    return labels


def _matrix_source(adata: Any, args: argparse.Namespace) -> tuple[Any, Any]:
    if args.expression_source == "X":
        matrix, index = adata.X, adata.var_names
    elif args.expression_source == "raw":
        if adata.raw is None:
            raise InputError("--expression-source raw was requested, but this object has no .raw.")
        matrix, index = adata.raw.X, adata.raw.var_names
    else:
        if not args.layer:
            raise InputError("--layer is required when --expression-source is layer.")
        if args.layer not in adata.layers:
            raise InputError(f"Layer {args.layer!r} does not exist. Available layers: {list(adata.layers)}")
        matrix, index = adata.layers[args.layer], adata.var_names
    if matrix is None:
        raise InputError(f"Expression source {args.expression_source!r} is empty.")
    _valid_index(index, f"{args.expression_source} gene identifiers")
    if matrix.shape != (adata.n_obs, len(index)):
        raise InputError("Selected expression matrix has incompatible dimensions.")
    return matrix, index


def _expression_slice(matrix: Any, rows: Any, columns: list[int], np: Any) -> Any:
    """Materialize only the requested genes, including for sparse inputs."""
    if not columns:
        return np.empty((len(rows), 0), dtype=float)
    # Select genes first, never densify the full expression matrix.
    selected = matrix[:, columns][rows, :]
    if hasattr(selected, "toarray"):
        selected = selected.toarray()
    try:
        values = np.asarray(selected, dtype=float)
    except (TypeError, ValueError) as exc:
        raise InputError("Selected expression values must be numeric.") from exc
    if values.shape != (len(rows), len(columns)):
        raise InputError("Selected gene slice has unexpected dimensions.")
    if not bool(np.isfinite(values).all()):
        raise InputError("Existing selected gene expression contains nonfinite values; resolve them before export.")
    return values


def prepare_exports(adata: Any, args: argparse.Namespace, np: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    """Validate inputs and prepare each lineage without modifying AnnData."""
    cell_ids = _valid_index(adata.obs_names, "Cell identifiers")
    _valid_index(adata.var_names, "Gene identifiers")
    if not adata.obs.columns.is_unique:
        raise InputError("obs column names must be unique.")
    required_keys = (args.lineage_key, args.cluster_key, args.group_key, args.sample_key)
    absent_keys = [key for key in dict.fromkeys(required_keys) if key not in adata.obs.columns]
    if absent_keys:
        raise InputError(f"Missing obs columns: {absent_keys}. Available columns: {list(adata.obs.columns)}")
    overlap = set(args.lymphoid_values) & set(args.myeloid_values)
    if overlap:
        raise InputError(f"Lymphoid and myeloid labels must not overlap: {sorted(overlap)}")
    for genes in (args.lymphoid_genes, args.myeloid_genes):
        collision = set(genes) & set(BASE_COLUMNS)
        if collision:
            raise InputError(f"Gene labels conflict with CSV metadata columns: {sorted(collision)}")
    if "X_umap" not in adata.obsm:
        raise InputError("obsm['X_umap'] is missing. Supply an already processed object with UMAP coordinates.")
    try:
        coordinates = np.asarray(adata.obsm["X_umap"], dtype=float)
    except (TypeError, ValueError) as exc:
        raise InputError("X_umap must contain numeric coordinates.") from exc
    if coordinates.ndim != 2 or coordinates.shape[0] != adata.n_obs or coordinates.shape[1] < 2:
        raise InputError("X_umap must have one row per cell and at least two columns.")
    if not bool(np.isfinite(coordinates).all()):
        raise InputError("X_umap contains nonfinite coordinates.")

    matrix, gene_index = _matrix_source(adata, args)
    lineage_series = adata.obs[args.lineage_key]
    if bool(lineage_series.isna().any()):
        raise InputError(f"obs[{args.lineage_key!r}] contains missing lineage annotations.")
    lineage_labels = [str(value) for value in lineage_series.tolist()]
    if any(not value.strip() for value in lineage_labels):
        raise InputError(f"obs[{args.lineage_key!r}] contains empty lineage annotations.")
    if len(set(lineage_labels)) != int(lineage_series.nunique()):
        raise InputError(f"Distinct values in obs[{args.lineage_key!r}] collapse to the same string label.")
    lineage_array = np.asarray(lineage_labels, dtype=object)
    exports: dict[str, Any] = {}
    manifest_lineages: dict[str, Any] = {}
    previously_selected: set[int] = set()
    for name, requested_labels, genes in (
        ("lymphoid", args.lymphoid_values, args.lymphoid_genes),
        ("myeloid", args.myeloid_values, args.myeloid_genes),
    ):
        absent_labels = sorted(set(requested_labels) - set(lineage_labels))
        if absent_labels:
            raise InputError(f"Unknown {name} lineage labels: {absent_labels}. Available labels: {sorted(set(lineage_labels))}")
        rows = np.flatnonzero(np.isin(lineage_array, requested_labels))
        if len(rows) == 0:
            raise InputError(f"The {name} filter selects no cells.")
        if previously_selected & set(rows.tolist()):
            raise InputError("Lineage filters select overlapping cells.")
        previously_selected.update(rows.tolist())
        clusters = _obs_labels(adata, args.cluster_key, rows, "cluster labels")
        groups = _obs_labels(adata, args.group_key, rows, "group labels")
        samples = _obs_labels(adata, args.sample_key, rows, "sample identifiers")
        positions = gene_index.get_indexer(genes)
        present_genes = [gene for gene, position in zip(genes, positions) if position >= 0]
        missing_genes = [gene for gene, position in zip(genes, positions) if position < 0]
        columns = [int(position) for position in positions if position >= 0]
        expression = _expression_slice(matrix, rows, columns, np)
        expression_column = {gene: i for i, gene in enumerate(present_genes)}
        csv_rows = []
        for row_number, cell_position in enumerate(rows):
            row = [cell_ids[int(cell_position)], float(coordinates[cell_position, 0]), float(coordinates[cell_position, 1]), clusters[row_number], groups[row_number], samples[row_number]]
            row.extend(float(expression[row_number, expression_column[gene]]) if gene in expression_column else "" for gene in genes)
            csv_rows.append(row)
        filename = f"cells_{name}.csv"
        exports[name] = {"filename": filename, "columns": [*BASE_COLUMNS, *genes], "rows": csv_rows}
        manifest_lineages[name] = {
            "csv": filename,
            "lineage_values": requested_labels,
            "n_cells": len(rows),
            "n_samples": len(set(samples)),
            "n_groups": len(set(groups)),
            "cells_per_cluster": dict(sorted(Counter(clusters).items())),
            "cells_per_group": dict(sorted(Counter(groups).items())),
            "cells_per_sample": dict(sorted(Counter(samples).items())),
            "requested_genes": genes,
            "present_genes": present_genes,
            "missing_genes": missing_genes,
            "missing_gene_representation": "Empty CSV fields (missing), never zero",
        }
    return exports, manifest_lineages


def export(adata: Any, args: argparse.Namespace, np: Any) -> dict[str, Any]:
    exports, manifest_lineages = prepare_exports(adata, args, np)
    output_dir = args.output.expanduser().resolve()
    input_path = args.input.expanduser().resolve()
    if input_path.parent == output_dir and input_path.name in {"cells_lymphoid.csv", "cells_myeloid.csv", "real_manifest.json"}:
        raise InputError("Output paths must not overwrite the input file.")
    output_dir.mkdir(parents=True, exist_ok=True)
    for prepared in exports.values():
        with (output_dir / prepared["filename"]).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(prepared["columns"])
            writer.writerows(prepared["rows"])
    manifest = {
        "schema_version": 1,
        "data_mode": "csv",
        "input_h5ad": str(input_path),
        "data_dir": str(output_dir),
        "expression_source": args.expression_source,
        "layer": args.layer if args.expression_source == "layer" else None,
        "assumption": "The selected expression matrix already contains normalized, log-transformed expression suitable for feature plots. This is a user assumption, not verified by this adapter.",
        "operations": "Read existing X_umap, obs annotations, and selected expression columns; no preprocessing, embedding, annotation, score generation, or hypothesis testing.",
        "umap_source": "obsm['X_umap'], first two columns",
        "lineage_key": args.lineage_key,
        "cluster_key": args.cluster_key,
        "group_key": args.group_key,
        "sample_key": args.sample_key,
        "n_input_cells": int(adata.n_obs),
        "n_exported_cells": sum(item["n_cells"] for item in manifest_lineages.values()),
        "lineages": manifest_lineages,
    }
    with (output_dir / "real_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    return manifest


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.expression_source == "layer" and not args.layer:
        parser.error("--layer is required with --expression-source layer")
    if args.expression_source != "layer" and args.layer:
        parser.error("--layer only applies to --expression-source layer")
    if not args.input.expanduser().is_file():
        parser.error(f"Input file does not exist: {args.input}")
    try:
        import anndata as ad
        import numpy as np
    except ImportError as exc:
        print(f"Cannot load the AnnData reader ({exc}). Install it with: python -m pip install anndata\nScanpy is not required for this export.", file=sys.stderr)
        return 2
    try:
        adata = ad.read_h5ad(args.input.expanduser())
        manifest = export(adata, args, np)
    except (InputError, OSError, ValueError, KeyError) as exc:
        print(f"Export failed: {exc}", file=sys.stderr)
        return 2
    print(f"Exported {manifest['n_exported_cells']} cells to {manifest['data_dir']}")
    for name, item in manifest["lineages"].items():
        print(f"  {name}: {item['n_cells']} cells, {item['n_samples']} samples, {item['n_groups']} groups")
        if item["missing_genes"]:
            print(f"  Missing {name} genes (kept as missing): {', '.join(item['missing_genes'])}")
    print("Expression is assumed to be already normalized and log-transformed; verify the chosen source before plotting.")
    print('Use the existing settings.json with "data_mode": "csv" and "data_dir" set to this output directory. This script does not change settings.json.')
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
