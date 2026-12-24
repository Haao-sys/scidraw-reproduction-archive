"""Deterministic synthetic data shaped to match the supplied figure's aesthetics.

These are *not* recovered measurements.  Values and geometry are design
estimates for a visual reproduction, with distinct ranges for each cell type.
Every public function is independent and reproducible so the plotting module
can replace any one table with real source data later.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


TREATMENTS = ("Nab-PTX", "Nab-PTX + ATZ", "PTX + ATZ", "PTX")


def _box_sample(rng, mean, spread, n, maximum, *, outlier=None):
    """A sparse, asymmetric measured-looking distribution, all synthetic."""
    z = rng.normal(0, 1, n)
    z = 0.86 * z + 0.12 * (z * z - 1)
    values = np.clip(mean + spread * z, 0.02, maximum)
    if outlier is not None:
        values[0] = outlier
    return values


def d_box_data(seed=731):
    """Return 2×4 panel specs with four arrays and independent y scales.

    Result is a list (row-major) of dicts: row, col, title, groups, values,
    ylim, yticks, and annotations.  Groups are NR.Pre, NR.Post, R.Pre, R.Post.
    """
    rng = np.random.default_rng(seed)
    means = ((58, 65, 70, 77), (23, 12, 17, 8), (3.1, 3.6, 2.9, 2.2), (21, 12, 15, 8),
             (70, 71, 62, 68), (1.3, 1.2, 14, 16), (4.0, 2.4, 3.0, 4.6), (26, 24, 20, 10))
    spreads = ((12, 8, 11, 7), (8, 10, 15, 4), (2.0, 1.4, 2.5, 1.0), (20, 9, 14, 7),
               (3.5, 1.0, 13, 8), (1.3, 1.0, 19, 22), (2.5, .35, 2.4, 3.2), (12, 4, 28, 7))
    limits = ((35, 105), (0, 43), (0, 21), (0, 70),
              (30, 92), (0, 84), (0, 14), (0, 90))
    ticks = ((40, 60, 80, 100), (0, 10, 20, 30, 40), (0, 10, 20), (0, 20, 40, 60),
             (30, 50, 70, 90), (0, 20, 40, 60, 80), (0, 5, 10), (0, 25, 50, 75))
    titles = ("T cells", "B cells", "NK cells", "Myeloid cells")
    annotations = (((1, 3, "0.17;0.23"), (2, 4, "0.16;0.23"), (1, 4, "0.066;0.23")),
                   ((1, 2, "0.12;0.48"),), (), ((2, 4, "0.066;0.26"),),
                   (), ((1, 3, "0.14;0.3"), (2, 4, "0.15;0.3")), (),
                   ((1, 3, "0.15;0.36"), (2, 4, "0.18;0.36")))
    result = []
    for i in range(8):
        arrays = [_box_sample(rng, means[i][j], spreads[i][j], (9, 5, 11, 7)[j],
                              limits[i][1] * .89)
                  for j in range(4)]
        # Isolated high observations, as in the source's otherwise low NK/B panels.
        if i == 2:
            arrays[0][0], arrays[1][0], arrays[2][0] = 14, 15, 17
        if i == 6:
            arrays[3][0] = 11
        if i == 7:
            # Shape fixture: broad lower quartiles with two isolated high
            # observations.  A high spread Gaussian incorrectly raised the
            # box/median, which materially changed the panel appearance.
            arrays[2] = np.array([1, 2, 3, 5, 8, 10, 15, 21, 24, 61, 65.], float)
            arrays[3] = np.array([1, 5, 7, 8, 10, 12, 14.], float)
        result.append(dict(row=i // 4, col=i % 4, title=titles[i % 4],
                           groups=("NR.Pre", "NR.Post", "R.Pre", "R.Post"),
                           values=arrays, ylim=limits[i], yticks=ticks[i],
                           annotations=annotations[i]))
    return result


def g_box_data(seed=971):
    """Return 2×4 panel specs with eight differently shaped group arrays.

    The fixed group sequence is blue Nab pre/post, orange Nab+ATZ pre/post,
    purple PTX+ATZ pre/post, then green PTX pre/post.  The plot owns labels.
    """
    rng = np.random.default_rng(seed)
    titles = (r"CD4$^{+}$ T cells", r"CD20$^{+}$ B cells", "Bfoc cells", "Plasma cells",
              r"CD8$^{+}$ T cells", "Myeloid cells (cDC,mono,macro)",
              r"CD56$^{+}$ NK cells", r"CD16$^{+}$ NK cells")
    means = ((55, 56, 56, 53, 44, 45, 51, 43),
             (7, 8, 9, 12, 17, 13, 3, 2),
             (1.4, 1.0, 1.3, 1.5, 7.0, .8, .6, .7),
             (5, 4, 6, 5, 6, 4, 9, 8),
             (31, 31, 25, 25, 21, 23, 9, 40),
             (10, 12, 11, 12, 20, 11, 6, 10),
             (1.1, 1.5, 2.0, 1.8, 1.0, .5, 1.4, 1.7),
             (1.2, 1.0, 2.0, 3.5, 1.6, 1.2, 1.5, 3.2))
    spreads = ((11, 4, 12, 10, 5, 2, 12, 5),
               (8, 4, 7, 15, 14, 14, 2, 1),
               (1.4, .5, 1.7, 1.5, 7, .5, .7, .6),
               (4, 2, 7, 4, 3, 2, 5, 3),
               (14, 11, 14, 13, 10, 5, 8, 6),
               (8, 5, 15, 14, 25, 15, 3, 6),
               (1.0, 1.1, 1.8, 1.4, .6, .3, 1.1, .5),
               (1.3, .8, 2.2, 3.7, 1.2, .8, 1.0, 2.5))
    limits = ((0, 110), (0, 85), (0, 40), (0, 75),
              (0, 110), (0, 105), (0, 12), (0, 40))
    ticks = ((0, 50, 100), (0, 50), (0, 20, 40), (0, 30, 60),
             (0, 50, 100), (0, 50, 100), (0, 5, 10), (0, 20, 40))
    annotations = (((1, 2, "0.16;0.64"),), (), (), (),
                   ((3, 4, "0.14;0.28"), (7, 8, "0.14;0.28")),
                   ((3, 4, "0.072;0.29"),), (), ((7, 8, "0.095;0.38"),))
    result = []
    for i in range(8):
        arrays = [_box_sample(rng, means[i][j], spreads[i][j], (10, 5, 11, 6, 9, 5, 8, 5)[j],
                              limits[i][1] * .80)
                  for j in range(8)]
        if i == 0:
            # Fix the whole shape so a caller's random seed cannot accidentally
            # turn the low purple group into a high-median group.
            arrays = [np.array(a, dtype=float) for a in (
                (25,46,49,51,53,55,58,62,65,74),
                (50,53,56,58,62),
                (33,41,46,49,52,55,58,62,67,72,79),
                (38,46,50,53,58,63),
                (39,40,41,42,43,44,45,46,47),
                (42,44,45,46,48),
                (20,43,48,50,53,57,63,91),
                (33,39,43,47,52),
            )]
        elif i == 1:
            arrays[2][0] = 60
        elif i == 2:
            arrays[2][0] = 25
            arrays[4] = np.array([.2,.7,1.5,2.1,3,6,12,15,29], float)
        elif i == 3:
            arrays[4][0] = 49
        elif i == 4:
            arrays[1][0] = 78
        elif i == 5:
            # Match the source's strongly right-skewed myeloid group shapes:
            # low Q1, wide purple IQR, and isolated orange high observation.
            arrays[2] = np.array([1,2,3,5,7,9,12,15,22,30,84], float)
            arrays[3] = np.array([1,3,8,10,17,35], float)
            arrays[4] = np.array([1,1,2,3,17,28,30,48,50], float)
            arrays[5] = np.array([1,3,8,14,32], float)
        elif i == 6:
            arrays[2][0] = 7.7
        elif i == 7:
            arrays[6][0], arrays[4][0] = 28, 12
        result.append(dict(row=i // 4, col=i % 4, title=titles[i],
                           values=arrays, ylim=limits[i], yticks=ticks[i],
                           annotations=annotations[i]))
    return result


def e_composition_data(seed=810):
    """Return (76-row table, group-ranges) for paired pre/post patient bars.

    x positions are patient/sample units with a 0.55-unit treatment gap.  Each
    patient has two adjacent bars and repeats its patient label.  Components
    sum to 100 for every sample; T cells (orange in the plot) dominate.
    """
    rng = np.random.default_rng(seed)
    patients = (("P037", "P038", "P041", "P032", "P039", "P031", "P034", "P040", "P059", "P016", "P060"),
                ("P054", "P045", "P051", "P049", "P058", "P056", "P052", "P026", "P047", "P053", "P057", "P042", "P046"),
                ("P019", "P010", "P012", "P007", "P017", "P002", "P004"),
                ("P022", "P020", "P013", "P025", "P018", "P023", "P003"))
    rows, ranges = [], []
    x = 0.0
    tissues = ("breast", "liver", "lung", "lymph node", "chest wall")
    for gi, patient_ids in enumerate(patients):
        start = x
        for j, patient in enumerate(patient_ids):
            response = "NR" if j >= len(patient_ids) - 2 else "R"
            # Smooth within-patient composition with biological-looking
            # differences between patients and a few blue/burgundy-rich bars.
            t_total = rng.uniform(48, 90)
            if j in (2, 7) or (gi == 2 and j in (0, 4)):
                t_total = rng.uniform(26, 58)
            remaining = 100 - t_total
            minor = rng.dirichlet([2.7, .55, 2.9]) * remaining
            pre = np.r_[t_total, minor]
            change = rng.normal([1.0, -1.0, .3, -.3], [7, 5, 2, 5])
            change -= change.mean()
            post = np.maximum(pre + change, .1)
            post *= 100 / post.sum()
            tissue = tissues[(j + gi) % len(tissues)]
            tumour_change = np.clip(-.94 + 1.1 * j / max(1, len(patient_ids)-1) + rng.normal(0, .07), -1, 1)
            for k, values in enumerate((pre, post)):
                rows.append(dict(sample=f"{patient}.{'Pre' if k == 0 else 'Post'}",
                                 patient=patient, treatment=TREATMENTS[gi], x=x,
                                 time="Pre" if k == 0 else "Post", tissue=tissue,
                                 response=response, tumor_change=float(tumour_change),
                                 Tcells=values[0], Bcells=values[1], NKcells=values[2],
                                 Myeloid=values[3]))
                x += 1
        ranges.append((start, x - 1))
        x += .55
    return pd.DataFrame(rows), ranges


F_PALETTE = {
    "CD4 T cell": "#F3756D", "CD8 T cell": "#F1A29C",
    "CD56 NK cell": "#70BCAF", "CD16 NK cell": "#A4D3CB",
    "pDC": "#D9CF8A", "CD20 B cell": "#A6C868",
    "Follicular B cell": "#B7D686", "Plasma cell": "#DF0C79",
    "Myeloid cell": "#7EA6BC", "Mast cell": "#AC8DAF",
}


def f_embedding_data(seed=1984):
    """Return a dense, irregular synthetic embedding table (x/y in 0–1).

    The geometry imitates organic islands, avoiding the previous sparse,
    symmetric Gaussian blobs.  Rows include x, y, cell_type, and color.
    """
    rng = np.random.default_rng(seed)
    # A cluster is a connected mixture of elliptical micro-islands.  Areas
    # deliberately match the visually dominant lower-left T cell region,
    # lower-right blue myeloid island, upper green B island, and red plasma.
    specs = {
        "CD4 T cell": ([(.24,.39,.084,.071, -.35), (.17,.48,.048,.041,.30),
                         (.29,.48,.050,.048,.50), (.23,.31,.054,.060,-.5)], 5700),
        "CD8 T cell": ([(.34,.52,.068,.051,.1), (.36,.43,.049,.042,-.5),
                         (.27,.60,.054,.039,-.2)], 2200),
        "CD56 NK cell": ([(.41,.25,.077,.051,-.4), (.48,.21,.047,.031,.2),
                           (.34,.26,.042,.032,.4)], 4100),
        "CD16 NK cell": ([(.48,.36,.067,.045,.4), (.51,.29,.039,.035,.1)], 1600),
        "pDC": ([(.59,.30,.026,.032,.4), (.62,.28,.024,.020,-.3)], 700),
        "CD20 B cell": ([(.45,.89,.059,.057,.60), (.48,.94,.041,.050,.35),
                          (.41,.86,.026,.031,-.2)], 2400),
        "Follicular B cell": ([(.40,.82,.026,.030,-.3)], 650),
        "Plasma cell": ([(.60,.70,.057,.028,.18), (.64,.68,.036,.020,-.35)], 1900),
        "Myeloid cell": ([(.78,.32,.042,.069,-.30), (.78,.41,.050,.040,.2),
                          (.75,.26,.036,.039,.2), (.80,.54,.024,.037,-.4)], 3400),
        "Mast cell": ([(.25,.85,.038,.023,-.3), (.31,.86,.026,.028,.4),
                       (.68,.53,.028,.021,.5), (.70,.57,.012,.013,.2)], 1150),
    }
    frames = []
    for name, (lobes, total) in specs.items():
        weights = np.array([sx * sy for _, _, sx, sy, _ in lobes])
        sizes = rng.multinomial(total, weights / weights.sum())
        clouds = []
        for (cx, cy, sx, sy, angle), size in zip(lobes, sizes):
            # Bounded ellipses retain an irregular silhouette while dense
            # scatter preserves the tiny-point texture in the supplied image.
            polar = rng.uniform(0, 2 * np.pi, size)
            rad = np.sqrt(rng.beta(1.2, 1.5, size))
            irregular = 1 + .12*np.sin(3*polar+.4) + .09*np.cos(5*polar-.8)
            u = rad * irregular * np.cos(polar)
            v = rad * irregular * np.sin(polar)
            x = cx + 1.62*(sx*u*np.cos(angle) - sy*v*np.sin(angle))
            y = cy + 1.62*(sx*u*np.sin(angle) + sy*v*np.cos(angle))
            # A slight common curved deformation suppresses a manufactured,
            # exact ellipse appearance in each connected island.
            x += .007*np.sin(23*y) + rng.normal(0,.003,size)
            y += .006*np.cos(24*x) + rng.normal(0,.003,size)
            clouds.append(np.c_[x,y])
        points = np.concatenate(clouds)
        frames.append(pd.DataFrame(dict(x=points[:,0], y=points[:,1],
                                         cell_type=name, color=F_PALETTE[name])))
    return pd.concat(frames, ignore_index=True)


H_CELL_ORDER = ("Myeloid", "CD56 NK", "pDC", "Mast", "CD4 T",
                "CD16 NK", "Plasma", "CD20 B", "Bfoc", "CD8 T")
H_PALETTE = {"Myeloid":"#80A9BB", "CD56 NK":"#E3C8D8", "pDC":"#BCC1D5",
             "Mast":"#626997", "CD4 T":"#EDAAA2", "CD16 NK":"#E8CF8E",
             "Plasma":"#B72571", "CD20 B":"#A8A866", "Bfoc":"#AF81A8",
             "CD8 T":"#86BBA5"}


def h_index_data(seed=791):
    """Return sorted synthetic effect points, with no regression relation.

    Table columns: treatment, row (0 predictive/1 therapeutic), rank, cell_type,
    value, color.  Every panel has ten ranked effects; x is just rank.
    """
    rng = np.random.default_rng(seed)
    values = ((-.235,-.178,-.019,-.013,-.009,.004,.011,.034,.078,.085),
              (-.335,-.205,-.126,-.068,-.026,.001,.006,.106,.116,.124),
              (-.231,-.153,-.118,-.058,-.010,.000,.035,.058,.190,.302),
              (-.365,-.194,-.071,.000,.016,.053,.087,.224,.336,.565),
              (-.406,-.086,-.034,-.019,-.009,.010,.021,.037,.060,.199),
              (-.127,-.111,-.063,-.007,.001,.008,.017,.112,.199,.205),
              (-.330,-.119,-.022,.000,.013,.026,.037,.045,.058,.554),
              (-.792,-.339,-.141,-.104,-.081,-.063,-.023,.001,.011,.018))
    row_orders = (
        ("Plasma","Bfoc","pDC","Mast","CD4 T","CD16 NK","CD20 B","Myeloid","CD8 T","CD56 NK"),
        ("CD16 NK","CD56 NK","Myeloid","CD8 T","pDC","Mast","CD20 B","Plasma","Bfoc","CD4 T"),
        ("CD8 T","Myeloid","Mast","pDC","CD4 T","CD16 NK","Plasma","CD56 NK","CD20 B","Bfoc"),
        ("CD16 NK","Myeloid","pDC","Mast","CD4 T","CD8 T","CD56 NK","CD20 B","Plasma","Bfoc"),
        ("Myeloid","CD56 NK","Mast","pDC","CD4 T","CD20 B","CD16 NK","Plasma","Bfoc","CD8 T"),
        ("CD8 T","Myeloid","Plasma","CD16 NK","Mast","pDC","CD20 B","CD56 NK","CD4 T","Bfoc"),
        ("Myeloid","Mast","pDC","CD16 NK","CD4 T","CD8 T","CD20 B","Plasma","CD56 NK","Bfoc"),
        ("Bfoc","CD20 B","Plasma","Mast","Myeloid","pDC","CD4 T","CD8 T","CD56 NK","CD16 NK"),
    )
    records = []
    for i, (panel_values, order) in enumerate(zip(values, row_orders)):
        row, col = divmod(i, 4)
        for rank, (v, cell) in enumerate(zip(panel_values, order)):
            records.append(dict(treatment=TREATMENTS[col], row=row, rank=rank+1,
                                cell_type=cell, value=v + rng.normal(0,.0007),
                                color=H_PALETTE[cell]))
    return pd.DataFrame(records)

