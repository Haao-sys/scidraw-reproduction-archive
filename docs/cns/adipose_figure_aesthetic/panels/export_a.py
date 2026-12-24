"""Panel a · 队列特征与测序方法
队列和网络使用演示数值。 仅供版式参考。
修改位置见 队列、组织来源、年龄、BMI、测序方法与整合指标。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_a.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_a import (Line2D, Polygon, Rectangle, _figure_square, _frame, colors, np)
from Fig1 import (PALETTE, STYLE, Text, configure_style)


# panel_a.py · L32–276
def draw_panel_a(fig, palette):
    """Draw panel a, returning ``(axes, source_data)``.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The shared 10.8 x 14.16 inch canvas.
    palette : dict
        Shared colors; the defaults below allow standalone reuse.

    Notes
    -----
    Study labels retain the source's visual hierarchy. Every numerical value
    below is approximate illustrative data for an aesthetic demonstration.
    No statistic is inferred from the reference image.
    """
    col = {
        "male": "#c1efcf", "female": "#69b88e", "age": "#9b7ba1",
        "bmi": "#f2bd45", "snSeq": "#719db6", "scSeq": "#d6e6f2",
        "STx": "#c7b1cc", "na": "#d6d6d6",
    }
    col.update(palette)
    authors = [
        "Massier et al. (#1)", "Massier et al. (#2)", "Massier et al. (#3)",
        "Sun et al.", "Emont et al. (#1)", "Emont et al. (#2)",
        "Hildreth et al.", "Vijay et al. (#1)", "Acosta et al.",
        "Merrick et al.", "Bäckdahl et al.", "Massier et al. (#4)",
        "Emont et al. (#3)", "Jaitin et al.", "Vijay et al. (#2)",
        "Karunakaran et al.", "Angueira et al.",
    ]
    depots = ["subcutaneous"] * 11 + ["omental"] * 5 + ["perivascular"]
    row_y = np.array([1.25, 2.25, 3.25, 4.25, 5.25, 6.25, 7.25, 8.25,
                      9.25, 10.25, 11.25, 13.8, 14.8, 15.8, 16.8, 17.8, 20.35])
    male = np.array([0, 0, 0, 0, 3, 0, 0, 4, 0, 0, 2, 0, 3, 0, 3, 1, 3])
    female = np.array([10, 2, 1, 0, 6, 9, 6, 9, 4, 1, 8, 5, 7, 1, 9, 1, 0])
    na = np.array([0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    age_ranges = np.array([
        [26, 66], [54, 62], [66, 66], [22, 77], [29, 68], [49, 71],
        [32, 43], [27, 67], [36, 61], [31, 31], [38, 66], [43, 61],
        [29, 73], [51, 51], [27, 60], [45, 61], [60, 64],
    ])
    bmi_ranges = np.array([
        [23, 43], [50, 54], [36, 36], [0, 0], [22, 48], [20, 36],
        [17, 34], [32, 54], [24, 33], [31, 31], [20, 36], [42, 54],
        [22, 50], [46, 46], [32, 54], [0, 0], [23, 35],
    ])
    objects_n = np.array([4100, 4200, 7100, 3900, 7700, 5600, 11100, 4500,
                          2700, 8400, 5900, 5600, 8600, 10000, 4000, 4300, 8300])
    counts_loge = np.array([8.5, 8.5, 8.5, 8.2, 9.3, 9.2, 9.8, 8.8,
                            7.0, 8.6, 9.1, 9.0, 9.6, 8.7, 8.7, 7.9, 9.1])
    methods = ["snSeq", "snSeq", "snSeq/scSeq", "snSeq", "snSeq", "scSeq",
               "scSeq", "scSeq", "scSeq", "scSeq", "STx", "snSeq", "snSeq",
               "snSeq", "scSeq", "scSeq", "snSeq"]
    # Each row: lower whisker, first quartile, median, third quartile, upper whisker.
    jaccard = np.array([
        [.26, .34, .37, .41, .51], [.30, .36, .39, .42, .48],
        [.12, .24, .29, .36, .46], [.14, .19, .22, .26, .35],
        [.13, .31, .40, .50, .74], [.08, .20, .26, .31, .45],
        [.025, .03, .035, .04, .06], [.06, .21, .26, .31, .46],
        [.00, .11, .17, .26, .37], [.07, .13, .18, .23, .34],
        [.01, .10, .15, .23, .35], [.09, .16, .20, .25, .34],
        [.12, .28, .39, .50, .74], [.08, .19, .25, .31, .47],
        [.07, .19, .27, .33, .52], [.04, .16, .22, .29, .39],
        [.04, .26, .35, .43, .59],
    ])
    rects = {
        "subjects": [.161, .674, .112, .305],
        "age": [.290, .674, .112, .305],
        "BMI": [.420, .674, .112, .305],
        "objects": [.550, .674, .014, .305],
        "method": [.583, .674, .014, .305],
        "Jaccard": [.610, .674, .111, .305],
    }
    axis_map = {name: fig.add_axes(rect, label=f"panel_a_{name}")
                for name, rect in rects.items()}
    for ax in axis_map.values():
        ax.set_ylim(21.7, -0.1)
        ax.set_yticks([])
        _frame(ax)

    subjects = axis_map["subjects"]
    subjects.set_xlim(0, 13)
    subjects.set_xticks([0, 5, 10])
    subjects.set_xlabel("subjects (n)", fontsize=10.5, labelpad=4)
    subjects.set_yticks(row_y)
    subjects.set_yticklabels(authors, fontsize=11.3)
    subjects.tick_params(axis="y", pad=4, length=3.2, width=0.7)
    _frame(subjects, left=True)
    subjects.grid(axis="x", color="#eeeeee", linewidth=0.75)
    for i, y in enumerate(row_y):
        start = 0
        for vals, key in [(male, "male"), (female, "female"), (na, "na")]:
            if vals[i] > 0:
                subjects.barh(y, vals[i], left=start, height=.73, color=col[key],
                              edgecolor="#7d8b7f", linewidth=.48, zorder=3)
            start += vals[i]

    for name, ranges, limits, ticks, color_key, label in [
        ("age", age_ranges, (20, 80), [30, 50, 70], "age", "age (years)"),
        ("BMI", bmi_ranges, (15, 56), [20, 30, 40, 50], "bmi", "BMI (kg/m²)"),
    ]:
        ax = axis_map[name]
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.grid(axis="x", color="#eeeeee", linewidth=.75)
        ax.set_xlabel(label, fontsize=10.5, labelpad=4)
        for y, (lo, hi) in zip(row_y, ranges):
            if hi == 0:
                continue
            if hi == lo:
                ax.plot([lo, lo], [y-.37, y+.37], color="#6b626b" if name == "age" else "#9b8652",
                        linewidth=1.0, zorder=3)
            else:
                ax.barh(y, hi-lo, left=lo, height=.73, color=col[color_key],
                        edgecolor="#776979" if name == "age" else "#a9945e", linewidth=.48, zorder=3)

    purple_map = colors.LinearSegmentedColormap.from_list(
        "metadata_purple", ["#f5e1f5", "#e8c9ee", "#d6afe6", "#b584d0"])
    object_colors = purple_map(np.clip((objects_n/1000 - 2)/10, 0, 1))
    bubble_sizes = 8 + (counts_loge-7) * 53
    objects_ax = axis_map["objects"]
    objects_ax.set_xlim(0, 1)
    objects_ax.scatter(np.full(len(row_y), .5), row_y, s=bubble_sizes,
                       c=object_colors, linewidths=.55, edgecolors="#8c7c90", zorder=4)
    objects_ax.set_xticks([.5], labels=[""])
    objects_ax.set_xlabel("objects", rotation=90, fontsize=10.5, labelpad=2)

    method_ax = axis_map["method"]
    method_ax.set_xlim(0, 1)
    method_ax.set_xticks([.5], labels=[""])
    method_ax.set_xlabel("method", rotation=90, fontsize=10.5, labelpad=2)
    for y, method in zip(row_y, methods):
        if method == "snSeq/scSeq":
            method_ax.add_patch(Polygon([[0, y-.37], [1, y-.37], [0, y+.37]],
                                       closed=True, facecolor=col["snSeq"], edgecolor="none"))
            method_ax.add_patch(Polygon([[1, y-.37], [1, y+.37], [0, y+.37]],
                                       closed=True, facecolor=col["scSeq"], edgecolor="none"))
            method_ax.add_patch(Rectangle((0, y-.37), 1, .74, facecolor="none",
                                          edgecolor="#71828c", linewidth=.5))
        else:
            method_ax.add_patch(Rectangle((0, y-.37), 1, .74, facecolor=col[method],
                                          edgecolor="#71828c", linewidth=.5))

    jac_ax = axis_map["Jaccard"]
    jac_ax.set_xlim(0, .78)
    jac_ax.set_xticks([0, .35, .7], labels=["0", "0.35", "0.70"])
    jac_ax.set_xlabel("Jaccard index", fontsize=10.5, labelpad=4)
    jac_ax.grid(axis="x", color="#eeeeee", linewidth=.75)
    _frame(jac_ax, right=True)
    for y, values, method in zip(row_y, jaccard, methods):
        low, q1, med, q3, high = values
        jac_ax.plot([low, high], [y, y], color="#555555", linewidth=.85, zorder=2)
        facecolor = col[method.split("/")[0]]
        jac_ax.add_patch(Rectangle((q1, y-.37), q3-q1, .74,
                                   facecolor=facecolor, edgecolor="#7c8791", linewidth=.55, zorder=3))
        jac_ax.plot([med, med], [y-.37, y+.37], color="#535c62", linewidth=.75, zorder=4)

    # Dividers and masked titles run over the complete metadata matrix.
    y_to_fig = lambda value: .674 + .305 * (21.7-value)/21.8
    section_dividers = [(.979, "subcutaneous white adipose tissue"),
                        (y_to_fig(12.55), "omental white adipose tissue"),
                        (y_to_fig(19.15), "perivascular white adipose tissue")]
    for fy, label in section_dividers:
        fig.add_artist(Line2D([.161, .721], [fy, fy], transform=fig.transFigure,
                              color="#333333", linewidth=.72, zorder=6))
        fig.text(.442, fy, label, ha="center", va="center", fontsize=11.1,
                 bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.8}, zorder=7)

    summary_spec = [
        ("samples", .948, 104, None, 145, [0, 40, 80, 120], "female", "samples (n)"),
        ("age", .856, 50, 17, 90, [0, 25, 50, 75], "age", "age (years)"),
        ("BMI", .764, 36, 12, 54, [0, 15, 30, 45], "bmi", "BMI (kg/m²)"),
        ("objects", .672, 40, None, 54, [0, 15, 30, 45], "snSeq", "objects (10⁴)"),
    ]
    summaries = {}
    for name, ybottom, value, err, xmax, ticks, key, xlabel in summary_spec:
        ax = fig.add_axes([.742, ybottom, .131, .032], label=f"panel_a_summary_{name}")
        ax.barh([.5], [value], height=.63, color=col[key], edgecolor="#777777", linewidth=.5)
        if err is not None:
            ax.errorbar(value, .5, xerr=[[0], [err]], color="#444444", linewidth=.8,
                        capsize=3.8, capthick=.8, fmt="none")
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 1)
        ax.set_xticks(ticks)
        ax.set_yticks([])
        _frame(ax, left=True, right=True, top=True)
        ax.set_xlabel(xlabel, fontsize=10.5, labelpad=4)
        axis_map[f"summary_{name}"] = ax
        summaries[name] = {"illustrative_value": value, "upper_error": err,
                           "unit": "n" if name == "samples" else "years" if name == "age"
                           else "kg/m²" if name == "BMI" else "10^4"}

    # Legend symbols are vectors so that the exported composition stays editable.
    legend_x = .891
    fig.text(legend_x, .953, "gender:", fontsize=10.5, ha="left", va="top")
    for row, (key, label) in enumerate([("male", "male"), ("female", "female"), ("na", "n/a")]):
        y = .929 - row*.014
        _figure_square(fig, (legend_x, y-.004), (.0095, .0075), col[key])
        fig.text(legend_x+.016, y, label, fontsize=10.5, ha="left", va="center")

    fig.text(legend_x, .867, "objects (10³):", fontsize=10.5, ha="left", va="bottom")
    n_gradient = 7
    for i in range(n_gradient):
        _figure_square(fig, (legend_x+i*.100/n_gradient, .852),
                       (.100/n_gradient, .0105), purple_map(i/(n_gradient-1)), edgecolor="none")
    fig.add_artist(Rectangle((legend_x, .852), .100, .0105, transform=fig.transFigure,
                             facecolor="none", edgecolor="#8a7c8e", linewidth=.5))
    fig.text(legend_x+.007, .846, "2", fontsize=10.5, ha="center", va="top")
    fig.text(legend_x+.094, .846, "12", fontsize=10.5, ha="center", va="top")

    fig.text(legend_x, .818, "counts (log$_e$):", fontsize=10.5, ha="left", va="top")
    bubble_ax = fig.add_axes([legend_x, .776, .103, .030], label="panel_a_counts_legend")
    bubble_ax.set_xlim(-.45, 3.45)
    bubble_ax.set_ylim(0, 1)
    bubble_ax.axis("off")
    bubble_ax.scatter(np.arange(4), np.full(4, .64),
                      s=8+(np.arange(7, 11)-7)*53, facecolors="#f8f8f8",
                      edgecolors="#888888", linewidths=.55, clip_on=False)
    for x, label in enumerate([7, 8, 9, 10]):
        bubble_ax.text(x, .10, str(label), ha="center", va="center", fontsize=10.5)
    axis_map["counts_legend"] = bubble_ax

    fig.text(legend_x, .749, "method:", fontsize=10.5, ha="left", va="top")
    for row, key in enumerate(["snSeq", "scSeq", "STx"]):
        y = .727 - row*.014
        _figure_square(fig, (legend_x, y-.004), (.0095, .0075), col[key])
        fig.text(legend_x+.016, y, key, fontsize=10.5, ha="left", va="center")

    source = {
        "status": "illustrative aesthetic fixtures; not scientific extraction",
        "studies": [
            {"study": authors[i], "depot": depots[i], "subjects_male": int(male[i]),
             "subjects_female": int(female[i]), "subjects_na": int(na[i]),
             "age_min_years": int(age_ranges[i, 0]), "age_max_years": int(age_ranges[i, 1]),
             "bmi_min": None if bmi_ranges[i, 1] == 0 else int(bmi_ranges[i, 0]),
             "bmi_max": None if bmi_ranges[i, 1] == 0 else int(bmi_ranges[i, 1]),
             "objects_n": int(objects_n[i]), "counts_loge": float(counts_loge[i]),
             "method": methods[i], "jaccard_whisker_low": float(jaccard[i, 0]),
             "jaccard_q1": float(jaccard[i, 1]), "jaccard_median": float(jaccard[i, 2]),
             "jaccard_q3": float(jaccard[i, 3]), "jaccard_whisker_high": float(jaccard[i, 4])}
            for i in range(len(authors))
        ],
        "summaries": summaries,
    }
    return list(axis_map.values()), source

def build_panel():
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    draw_panel_a(fig, PALETTE)
    (label, x, y) = ('a', 0.012, 0.998)
    fig.text(x, y, label, fontsize=23.5, ha='left', va='top', fontweight='normal')
    for text in fig.findobj(Text):
        text.set_fontsize(text.get_fontsize() * STYLE['typography_scale'])
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_a.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
