"""CSV-driven marker and composition panels for the aesthetic demonstration."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle


CELL_TYPES = (
    "Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocyte",
    "OPC", "Microglia", "Vascular",
)
GENE_FAMILIES = (
    ("Excitatory", ("NRGN", "CAMK2A", "SLC17A7")),
    ("Inhibitory", ("DLX1", "GAD2", "GAD1")),
    ("Astrocyte", ("GFAP", "ALDH1L1", "AQP4")),
    ("Oligodendrocyte", ("MAG", "MOG", "MOBP")),
    ("OPC", ("OLIG1", "VCAN", "PDGFRA")),
    ("Microglia", ("CSF1R", "CX3CR1", "P2RY12")),
    ("Vascular", ("VWF", "FLT1", "CLDN5")),
)
COHORTS = ("All", "Cohort 1", "Cohort 2", "Cohort 3", "Cohort 4", "Cohort 5")
STACK_ORDER = ("Vascular", "Microglia", "OPC", "Oligodendrocyte",
               "Astrocyte", "Inhibitory", "Excitatory")


def rect(x, y, w, h):
    """Convert design pixels, measured from the upper left, to figure units."""
    return (x / 1440, 1 - (y + h) / 970, w / 1440, h / 970)


def _text(fig, x, y, label, **kwargs):
    return fig.text(x / 1440, 1 - y / 970, label, **kwargs)


def ensure_demo_tables(base):
    """Initialize demonstration CSVs once; existing user values are preserved."""
    source = Path(base) / "source_data"
    source.mkdir(parents=True, exist_ok=True)
    marker_file = source / "marker_demo.csv"
    if not marker_file.exists():
        rng = np.random.default_rng(20261005)
        dominant = {
            "Excitatory": ((92, .74), (96, .92), (78, .80)),
            "Inhibitory": ((34, .86), (63, .78), (81, .88)),
            "Astrocyte": ((91, .85), (94, .94), (87, .93)),
            "Oligodendrocyte": ((84, .88), (95, .95), (93, .96)),
            "OPC": ((91, .99), (100, 1.00), (83, .99)),
            "Microglia": ((88, 1.00), (63, .98), (77, 1.00)),
            "Vascular": ((43, .97), (55, .99), (48, .98)),
        }
        off_target = {
            ("Inhibitory", "NRGN"): (19, .10),
            ("Inhibitory", "CAMK2A"): (61, .46),
            ("OPC", "GAD1"): (53, .64),
            ("OPC", "GFAP"): (24, .07),
            ("OPC", "ALDH1L1"): (39, .41),
            ("Astrocyte", "OLIG1"): (13, .12),
            ("Astrocyte", "VCAN"): (43, .27),
            ("Oligodendrocyte", "OLIG1"): (45, .64),
            ("Vascular", "GFAP"): (26, .22),
            ("Vascular", "ALDH1L1"): (13, .14),
            ("Vascular", "AQP4"): (15, .10),
            ("Microglia", "FLT1"): (14, .18),
        }
        with marker_file.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[
                "cell_type", "gene", "percent_expressed", "average_expression",
                "marker_family",
            ])
            writer.writeheader()
            for family, genes in GENE_FAMILIES:
                for gene_index, gene in enumerate(genes):
                    for cell_type in CELL_TYPES:
                        percent = float(rng.uniform(1.1, 9.4))
                        expression = float(rng.uniform(.015, .105))
                        if cell_type == family:
                            percent, expression = dominant[family][gene_index]
                        elif (cell_type, gene) in off_target:
                            percent, expression = off_target[(cell_type, gene)]
                        writer.writerow({
                            "cell_type": cell_type, "gene": gene,
                            "percent_expressed": f"{percent:.3f}",
                            "average_expression": f"{expression:.4f}",
                            "marker_family": family,
                        })

    composition_file = source / "composition_demo.csv"
    if not composition_file.exists():
        # Values are demonstration parameters in the same visual proportions.
        fractions = {
            "Control": (
                (.012, .060, .051, .251, .156, .139, .331),
                (.010, .038, .055, .251, .108, .149, .389),
                (.005, .041, .047, .191, .078, .176, .462),
                (.008, .062, .050, .652, .082, .082, .064),
                (.032, .036, .032, .222, .395, .071, .212),
                (.015, .156, .061, .259, .176, .144, .189),
            ),
            "AD": (
                (.013, .057, .050, .331, .164, .149, .236),
                (.017, .044, .062, .268, .107, .141, .361),
                (.006, .037, .039, .294, .057, .152, .415),
                (.006, .080, .048, .557, .084, .114, .111),
                (.032, .038, .026, .331, .410, .056, .107),
                (.010, .072, .052, .343, .176, .131, .216),
            ),
        }
        with composition_file.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[
                "condition", "cohort", "cell_type", "proportion",
            ])
            writer.writeheader()
            for condition, samples in fractions.items():
                for cohort, proportions in zip(COHORTS, samples):
                    if not np.isclose(sum(proportions), 1.0):
                        raise ValueError(f"Demonstration proportions do not sum to 1: {condition}/{cohort}")
                    for cell_type, proportion in zip(STACK_ORDER, proportions):
                        writer.writerow({
                            "condition": condition, "cohort": cohort,
                            "cell_type": cell_type, "proportion": f"{proportion:.5f}",
                        })


def _read_markers(base):
    path = Path(base) / "source_data" / "marker_demo.csv"
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    records = {}
    for row in rows:
        key = row["cell_type"], row["gene"]
        if key in records:
            raise ValueError(f"Duplicate marker record: {key}")
        percent = float(row["percent_expressed"])
        expression = float(row["average_expression"])
        if not 0 <= percent <= 100 or not np.isfinite(expression):
            raise ValueError(f"Invalid marker value: {key}")
        records[key] = percent, expression
    required = {(cell_type, gene) for _, genes in GENE_FAMILIES
                for gene in genes for cell_type in CELL_TYPES}
    if not required.issubset(records):
        raise ValueError(f"Marker CSV missing {len(required - records.keys())} required records")
    return records


def _read_composition(base):
    path = Path(base) / "source_data" / "composition_demo.csv"
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    records = {}
    for row in rows:
        key = row["condition"], row["cohort"], row["cell_type"]
        if key in records:
            raise ValueError(f"Duplicate composition record: {key}")
        proportion = float(row["proportion"])
        if not 0 <= proportion <= 1:
            raise ValueError(f"Composition proportion must be between 0 and 1: {key}")
        records[key] = proportion
    for condition in ("Control", "AD"):
        for cohort in COHORTS:
            values = [records[(condition, cohort, cell_type)] for cell_type in STACK_ORDER]
            if not np.isclose(sum(values), 1.0, atol=1e-4):
                raise ValueError(f"Composition proportions must sum to 1: {condition}/{cohort}")
    return records


def draw_panel_b(fig, style, base):
    """Draw seven marker triplets from source_data/marker_demo.csv."""
    ensure_demo_tables(base)
    records = _read_markers(base)
    cmap = LinearSegmentedColormap.from_list("marker_expression", [
        "#F3D63A", "#EE9839", "#DF5260", "#9D164E", "#25213D",
    ])
    expression_values = [values[1] for values in records.values()]
    lo, hi = min(0.0, min(expression_values)), max(expression_values)
    norm = Normalize(vmin=lo, vmax=max(hi, lo + 1e-6))
    max_area = float(style.get("dot_percent_max_area", 76))
    axes = []
    for family_index, (family, genes) in enumerate(GENE_FAMILIES):
        ax = fig.add_axes(rect(775 + family_index * 80, 40, 73, 295))
        axes.append(ax)
        xs, ys, percentages, expressions = [], [], [], []
        for gene_index, gene in enumerate(genes):
            for row_index, cell_type in enumerate(CELL_TYPES):
                percent, expression = records[cell_type, gene]
                xs.append(gene_index)
                ys.append(row_index)
                percentages.append(percent)
                expressions.append(expression)
        ax.scatter(xs, ys, s=np.asarray(percentages) * max_area / 100,
                   c=expressions, cmap=cmap, norm=norm,
                   edgecolors="#292929", linewidths=.35, zorder=3)
        ax.set(xlim=(-.55, 2.55), ylim=(6.6, -.6),
               xticks=np.arange(3), yticks=[])
        ax.set_xticklabels(genes, rotation=90, fontsize=7.2, fontstyle="italic")
        ax.tick_params(axis="x", length=2.1, width=.45, pad=1.6)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#424242")
            spine.set_linewidth(.5)

    # The aligned annotation band is a separate axis, so labels are unclipped.
    band = fig.add_axes(rect(757, 40, 13, 295))
    band.set(xlim=(0, 1), ylim=(6.6, -.6))
    for row_index, cell_type in enumerate(CELL_TYPES):
        band.add_patch(Rectangle((0, row_index - .6), 1, 1.2,
                                 facecolor=style["palette"][cell_type],
                                 edgecolor="none"))
        center_y = 40 + (row_index + .6) * 295 / 7.2
        _text(fig, 751, center_y, cell_type, ha="right", va="center", fontsize=7.3)
    band.axis("off")

    _text(fig, 1377, 51, "Percent\nExpressed", ha="center", va="top", fontsize=7.3)
    legend = fig.add_axes(rect(1350, 90, 82, 106))
    legend.set(xlim=(0, 82), ylim=(106, 0))
    for percent, y in zip((25, 50, 75, 100), (10, 36, 61, 91)):
        legend.scatter([18], [y], s=percent * max_area / 100,
                       facecolors="#D0D0D0", edgecolors="#474747", linewidths=.4)
        legend.text(34, y, f"{percent}%", ha="left", va="center", fontsize=6.8)
    legend.axis("off")
    _text(fig, 1377, 216, "Average\nExpression", ha="center", va="top", fontsize=7.2)
    cb = fig.add_axes(rect(1360, 258, 20, 134))
    cb.imshow(np.linspace(1, 0, 256)[:, None], cmap=cmap, norm=Normalize(0, 1),
              aspect="auto", extent=(0, 1, 0, 1))
    cb.set_axis_off()
    for y, label in ((261, "High"), (325, "Mid"), (389, "Low")):
        _text(fig, 1387, y, label, ha="left", va="center", fontsize=6.8)
    return axes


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
