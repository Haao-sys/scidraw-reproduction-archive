"""Reusable Matplotlib layouts reconstructed from the MsTt reference figures.

The functions accept data and display parameters. They do not load project files or
calculate differential expression, enrichment, significance, or uncertainty.
"""
from collections.abc import Mapping
from textwrap import wrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Wedge
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


STYLE = {
    "font.family": ["Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 9,
    "axes.labelsize": 9,
    "axes.linewidth": .65,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "axes.unicode_minus": True,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
}
PALETTE = ("#76A7C2", "#EDAC77", "#80B97D", "#795FA3", "#D14A3E", "#66C2A5",
           "#E78AC3", "#56B4E9", "#D9C27E", "#5E4EA1", "#BC8763", "#B3B3B3")
LOWER = "#3977AE"
HIGHER = "#D14A3E"
NEUTRAL = "#B3B3B3"
STRIP = "#E7E7E7"


def _require(frame, fields):
    missing = set(fields).difference(frame.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")


def _colors(order, colors):
    if not order or len(set(order)) != len(order):
        raise ValueError("Supply a nonempty sequence of unique labels.")
    if colors is None:
        if len(order) > len(PALETTE):
            raise ValueError("Supply a palette for more than 12 categories.")
        return dict(zip(order, PALETTE))
    if not set(order).issubset(colors):
        raise ValueError("The supplied palette must cover all requested categories.")
    return {key: colors[key] for key in order}


def _log_probability(values, column):
    p = np.asarray(values, dtype=float)
    if not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError(f"{column} must contain finite values in [0, 1].")
    return -np.log10(np.maximum(p, 1e-300))


def _frame(ax, color="#606060"):
    for spine in ax.spines.values():
        spine.set(linewidth=.65, color=color)


@mpl.rc_context(STYLE)
def raincloud(groups: Mapping, *, ylabel: str, colors=None, point_cap=250, seed=17):
    """Vertical value axis with left-hand observations, a box at the hinge and a right half violin."""
    order = list(groups)
    cmap = _colors(order, colors)
    if point_cap < 1:
        raise ValueError("point_cap must be positive.")
    rng = np.random.default_rng(seed)
    fig, ax = plt.subplots(figsize=(max(4.4, len(order)*.84+1.1), 4.05), layout="constrained")
    for i, key in enumerate(order):
        values = np.asarray(groups[key], dtype=float).reshape(-1)
        values = values[np.isfinite(values)]
        if values.size < 2:
            raise ValueError(f"{key} needs two or more finite observations.")
        color = cmap[key]
        hinge = i+.13
        if np.ptp(values) > 0:
            body = ax.violinplot(values, positions=[hinge], widths=.58, side="high",
                                 orientation="vertical", points=180, showextrema=False)
            body["bodies"][0].set(facecolor=color, edgecolor="#353535", linewidth=.68, alpha=.76)
        ax.boxplot(values, positions=[hinge], widths=.105, patch_artist=True, showfliers=False,
                   manage_ticks=False, boxprops={"facecolor":"white", "edgecolor":"#353535", "linewidth":.75},
                   medianprops={"color":"#252525", "linewidth":1.05},
                   whiskerprops={"color":"#353535", "linewidth":.7},
                   capprops={"color":"#353535", "linewidth":.7})
        dots = rng.choice(values, size=min(point_cap, values.size), replace=False)
        ax.scatter(i-.14+rng.uniform(-.115, .115, dots.size), dots, color=color, alpha=.56,
                   s=7, lw=0, rasterized=dots.size > 200)
    ax.set(xticks=range(len(order)), xticklabels=order, ylabel=ylabel, xlim=(-.49,len(order)-.48))
    ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.margins(y=.06)
    _frame(ax)
    return fig


def _select_labels(frame, qmax, limit):
    if "label" not in frame or limit <= 0:
        return frame.iloc[:0]
    take = frame[frame.q.lt(qmax) & frame.label.notna() & frame.label.ne("")]
    items = [take[take.effect.lt(0)].nsmallest(limit,"q"), take[take.effect.gt(0)].nsmallest(limit,"q")]
    return pd.concat(items)


def _move_labels(ax, frame, xkey, ykey, separation, yrange, xspace, color):
    if frame.empty:
        return
    ordered = frame.sort_values(ykey)
    target = ordered[ykey].to_numpy(dtype=float).copy()
    lo, hi = yrange
    for i in range(1, len(target)):
        target[i] = max(target[i],target[i-1]+separation)
    target = target - max(0,target[-1]-hi)
    target = target + max(0,lo-target[0])
    xlo, xhi = ax.get_xlim()
    for (_, row), yy in zip(ordered.iterrows(), target):
        x = row[xkey]
        left = x + xspace > xhi - .16*(xhi-xlo)
        dx = -xspace if left else xspace
        ax.annotate(str(row.label), (x,row[ykey]), xytext=(x+dx,yy),
                    ha="right" if left else "left", va="center",
                    fontsize=7.2, color=color, clip_on=False,
                    arrowprops={"arrowstyle":"-", "lw":.35, "color":color, "shrinkA":1, "shrinkB":1})


@mpl.rc_context(STYLE)
def faceted_volcano(frame, *, panel_order, colors=None, alpha=.05, labels_per_tail=2):
    """Horizontal volcano facets with panel color, shared scales and header strips."""
    _require(frame, ["panel","effect","q"])
    panel_order = list(panel_order)
    cmap = _colors(panel_order,colors)
    t = frame[frame.panel.isin(panel_order)].copy()
    if set(t.panel) != set(panel_order):
        raise ValueError("Each requested volcano panel needs at least one row.")
    t["score"] = _log_probability(t.q,"q")
    if not np.isfinite(t.effect).all() or not 0 < alpha < 1:
        raise ValueError("Effects must be finite and alpha must be between zero and one.")
    xmax = 1.08*max(float(t.score.max()),-np.log10(alpha),1)
    ymax = 1.12*max(float(t.effect.abs().max()),.5)
    figure, axes = plt.subplots(1,len(panel_order),sharex=True,sharey=True,squeeze=False,
                                figsize=(max(4.5,1.85*len(panel_order)+1),3.8), layout="constrained")
    figure.get_layout_engine().set(wspace=.027, w_pad=.065)
    for ax,panel in zip(axes.flat,panel_order):
        d = t[t.panel.eq(panel)]
        sig = d.q.lt(alpha)
        ax.scatter(d.loc[~sig,"score"], d.loc[~sig,"effect"], s=4.5, color=NEUTRAL, alpha=.52, lw=0,
                   rasterized=True)
        ax.scatter(d.loc[sig,"score"],d.loc[sig,"effect"], s=11.5,color=cmap[panel],alpha=.93,lw=0)
        ax.axhline(0, color=".56", linestyle=(0,(2,2)), linewidth=.78)
        ax.axvline(-np.log10(alpha), color=".77", linestyle=(0,(2,3)), linewidth=.52)
        ax.set(xlim=(0,xmax),ylim=(-ymax,ymax))
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.add_patch(Rectangle((0,1),1,.087,transform=ax.transAxes,clip_on=False,
                               facecolor=STRIP,edgecolor="#606060",linewidth=.65))
        ax.text(.5,1.044,panel,ha="center",va="center",transform=ax.transAxes,
                fontsize=8.2,fontweight="bold",clip_on=False)
        labels = _select_labels(d,alpha,labels_per_tail)
        _move_labels(ax,labels,"score","effect",.095*ymax,(-.89*ymax,.89*ymax),.045*xmax,cmap[panel])
        _frame(ax)
    axes[0,0].set_ylabel(r"$\log_2$ fold change")
    figure.supxlabel(r"$-\log_{10}$ adjusted $P$",fontsize=9.2)
    return figure


@mpl.rc_context(STYLE)
def volcano_and_terms(genes, terms, *, comparison, alpha=.05, lower=LOWER, higher=HIGHER,
                      share_term_scale=False):
    """Volcano plus two adjacent term bar panels, each term followed by a supporting-gene line."""
    _require(genes, ["effect","p","q"])
    _require(terms, ["direction","term","q","genes"])
    if not set(terms.direction).issubset({"lower","higher"}):
        raise ValueError("Term direction must be lower or higher.")
    if not np.isfinite(genes.effect).all() or not 0 < alpha < 1:
        raise ValueError("Effects must be finite and alpha must be between zero and one.")
    py = _log_probability(genes.p,"p")
    _log_probability(genes.q,"q")
    z = terms.copy()
    z["score"] = _log_probability(terms.q,"term q")
    n = max(z.direction.value_counts().max() if len(z) else 0,3)
    fig, axes = plt.subplots(1,3,figsize=(12.5,max(3.55,n*.55+.65)),
                             gridspec_kw={"width_ratios":[.98,1.15,1.15]},layout="constrained")
    a, b, c = axes
    sig = genes.q.lt(alpha)
    a.scatter(genes.loc[~sig,"effect"],py[~sig],s=5,color=NEUTRAL,alpha=.55,lw=0,rasterized=True)
    for side,color in [(genes.effect.lt(0),lower),(genes.effect.gt(0),higher)]:
        a.scatter(genes.loc[sig&side,"effect"],py[sig&side],s=11,color=color,lw=0,alpha=.9)
    a.axvline(0,color=".66",lw=.62,linestyle="--")
    a.set(title=comparison,xlabel=r"$\log_2$ fold change",ylabel=r"$-\log_{10}$ gene $P$")
    a.set_ylim(bottom=0)
    _frame(a)
    for ax,key,title,color in [(b,"lower","Negative enrichment",lower),(c,"higher","Positive enrichment",higher)]:
        d=z[z.direction.eq(key)].sort_values(["q","term"],kind="stable")
        max_score = z.score.max() if share_term_scale and len(z) else d.score.max() if len(d) else 1.
        ax.set(title=title, xlim=(0,max(float(max_score),1)*1.08),
               ylim=(n-.23,-.57), yticks=[],xlabel=r"$-\log_{10}$ term FDR")
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.spines[["top","right"]].set_visible(False)
        if d.empty:
            ax.text(.5,.55,"No terms supplied",transform=ax.transAxes,ha="center",color=".35")
        for y,r in enumerate(d.itertuples()):
            ax.barh(y-.07,r.score,height=.39,color=color,alpha=.57 if r.q<alpha else .25,lw=0)
            # Anchor the two lines to the panel start, even for a short or zero bar.
            tx = ax.get_xlim()[1]*.014
            ax.text(tx,y-.105,"\n".join(wrap(str(r.term),42,max_lines=1,placeholder="…")),
                    ha="left",va="center",fontsize=8.2)
            ax.text(tx,y+.25,"\n".join(wrap(str(r.genes),53,max_lines=1,placeholder="…")),
                    ha="left",va="center",fontsize=7.1,color="#444444")
    for ax,name in zip(axes,("a","b","c")):
        ax.set_title(name,loc="left",fontweight="bold")
    return fig


@mpl.rc_context(STYLE)
def bubble_heatmap(frame, *, column_order, modules, value_label,
                   size_label="Detected cells", cmap="Greens", value_range=None):
    """Vertically stacked, boxed marker panels with category strips and two shared keys."""
    _require(frame,["column","feature","fraction","value"])
    column_order = list(column_order)
    all_features = [f for group in modules.values() for f in group]
    if not modules or not all_features or len(set(all_features)) != len(all_features):
        raise ValueError("Supply nonempty modules with unique feature names.")
    if len(set(column_order)) != len(column_order) or not column_order:
        raise ValueError("Supply unique column labels.")
    t = frame[frame.feature.isin(all_features)&frame.column.isin(column_order)].copy()
    if t.duplicated(["feature","column"]).any():
        raise ValueError("Each feature/column pair must have at most one row.")
    if t.empty or t.value.notna().sum()==0:
        raise ValueError("Supply at least one observed feature/column value.")
    if t.fraction.dropna().lt(0).any() or t.fraction.dropna().gt(1).any():
        raise ValueError("The fraction column must lie between zero and one.")
    if not t.value.notna().equals(t.fraction.notna()):
        raise ValueError("Supply both color and size values for an observed cell.")
    if not np.isfinite(t.value.dropna()).all():
        raise ValueError("Observations must be finite.")
    lo, hi = value_range if value_range is not None else (min(0,float(t.value.min())),float(t.value.max()))
    if hi <= lo:
        hi = lo+1
    norm = mpl.colors.Normalize(vmin=lo,vmax=hi)
    fig = plt.figure(figsize=(max(6,len(column_order)*.35+3.15),max(4.2,.278*len(all_features)+1.7)),
                     layout="constrained")
    n_modules = len(modules)
    grid = fig.add_gridspec(n_modules,3, width_ratios=[.24,max(2.4,len(column_order)*.34),1.26],
                           height_ratios=[len(x) for x in modules.values()])
    fig.get_layout_engine().set(hspace=.03,h_pad=.045,wspace=.025)
    for i,(group, features) in enumerate(modules.items()):
        if not features:
            raise ValueError(f"Module {group} is empty.")
        strip = fig.add_subplot(grid[i,0])
        strip.set(xticks=[],yticks=[],facecolor=STRIP)
        strip.spines[:].set_visible(False)
        strip.text(.5,.5,group,rotation=90,ha="center",va="center",transform=strip.transAxes,fontsize=8.4)
        ax = fig.add_subplot(grid[i,1])
        key = pd.MultiIndex.from_product([features,column_order],names=["feature","column"])
        d=t.set_index(["feature","column"]).reindex(key)
        x=np.tile(np.arange(len(column_order)),len(features))
        y=np.repeat(np.arange(len(features)),len(column_order))
        observed=d.fraction.notna().to_numpy()
        ax.scatter(x[observed],y[observed],s=4+43*d.fraction[observed],c=d.value[observed],cmap=cmap,norm=norm,
                   lw=.45,edgecolor="#545454")
        ax.scatter(x[~observed],y[~observed],s=8.5,marker="x",lw=.63,color="#ADADAD")
        ax.set(ylim=(len(features)-.45,-.55),xlim=(-.55,len(column_order)-.45),
               yticks=range(len(features)), yticklabels=features, xticks=range(len(column_order)))
        ax.set_xticklabels(column_order if i==n_modules-1 else [],rotation=60,ha="right")
        ax.tick_params(length=0,pad=3)
        _frame(ax)
    side=fig.add_subplot(grid[:,2])
    side.axis("off")
    color_axis=side.inset_axes([.10,.56,.18,.36])
    cbar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=color_axis)
    side.text(.09,.96,value_label,transform=side.transAxes,ha="left",va="bottom",fontsize=8.2)
    cbar.ax.tick_params(labelsize=7.5,length=2)
    samples=[20,40,60,80,100]
    marker_key=[Line2D([],[],ls="",marker="o",markerfacecolor="white",markeredgecolor="#545454",
                       markeredgewidth=.55,markersize=np.sqrt(4+43*p/100),label=f"{p}%") for p in samples]
    marker_key.append(Line2D([],[],ls="",marker="x",markeredgecolor="#ADADAD",
                            markersize=4,label="Missing"))
    side.legend(handles=marker_key,title=size_label,loc="upper left",bbox_to_anchor=(.01,.49),
                borderaxespad=0,labelspacing=.45,handletextpad=.4,alignment="left")
    return fig


@mpl.rc_context(STYLE)
def forest_table(frame, *, effect_label, interval_label, stat_label="Adjusted P",
                 sample_label="n", reference=0., lower=LOWER, higher=HIGHER):
    """Aligned labels, n, forest plot and numeric effect, interval, and statistic columns."""
    _require(frame,["label","n","estimate","minimum","maximum","stat"])
    if frame.empty or frame.label.duplicated().any():
        raise ValueError("Supply at least one row and unique labels.")
    d=frame.reset_index(drop=True)
    coords = d[["estimate","minimum","maximum"]].to_numpy(dtype=float)
    complete = np.isfinite(coords).all(axis=1)
    if not complete.any() or (np.isfinite(coords).any(axis=1) & ~complete).any():
        raise ValueError("A row needs either three finite effect fields or three missing fields.")
    if (d.loc[complete,"minimum"]>d.loc[complete,"maximum"]).any():
        raise ValueError("Interval minima cannot exceed their maxima.")
    fig,axes=plt.subplots(1,4,sharey=True,figsize=(10.1,max(3.05,len(d)*.276+1.08)),
                          gridspec_kw={"width_ratios":[2,.54,2.9,2.15]},layout="constrained")
    a, b, c, e = axes
    for ax, label in zip((a,b),("Feature", sample_label)):
        ax.axis("off")
        ax.text(0,1.025,label,transform=ax.transAxes,fontweight="bold",fontsize=8.8)
    e.axis("off")
    e.text(0,1.025,interval_label,transform=e.transAxes,fontweight="bold",fontsize=8.8)
    e.text(1,1.025,stat_label,transform=e.transAxes,ha="right",fontweight="bold",fontsize=8.8)
    rows=np.arange(len(d))
    c.hlines(rows[complete],d.minimum[complete],d.maximum[complete],color="#858585",lw=.95)
    xpos = d.estimate[complete]
    for side,color in [(xpos.lt(reference),lower),(xpos.ge(reference),higher)]:
        c.scatter(xpos[side],rows[complete][side],s=28,marker="s",color=color,lw=.42,
                  edgecolor="#262626",zorder=4)
    c.axvline(reference,color=".47",ls="--",lw=.7)
    c.set(yticks=[],ylim=(len(d)-.53,-.49),xlabel=effect_label)
    c.xaxis.set_major_locator(MaxNLocator(6))
    c.spines[["left","right","top"]].set_visible(False)
    for y,r in d.iterrows():
        if y%2==1:
            for ax in axes:
                ax.axhspan(y-.48,y+.48,facecolor="#F6F6F6",zorder=-5,lw=0)
        a.text(0,y,str(r.label),transform=a.get_yaxis_transform(),va="center",fontsize=8.5)
        b.text(0,y,str(r.n),transform=b.get_yaxis_transform(),va="center",fontsize=8.5)
        text=f"{r.estimate:.2f}  [{r.minimum:.2f}, {r.maximum:.2f}]" if complete[y] else "—"
        e.text(0,y,text,transform=e.get_yaxis_transform(),va="center",fontsize=8.5)
        e.text(1,y,str(r.stat),transform=e.get_yaxis_transform(),va="center",ha="right",fontsize=8.5)
    return fig


@mpl.rc_context(STYLE)
def ring_embedding(frame, *, category_order, category_colors=None, tracks, label_aliases=None):
    """Place a uniformly scaled embedding inside a category ring and stacked metadata rings.

    Tracks is a mapping of input columns to value-to-color maps. A band's segments
    show within-category cell fractions, not links to nearby embedding coordinates.
    """
    category_order=list(category_order)
    palette=_colors(category_order,category_colors)
    _require(frame,["x","y","category",*tracks])
    if len(tracks)>3:
        raise ValueError("Use up to three concentric metadata tracks.")
    d=frame[frame.category.isin(category_order)].copy()
    if set(d.category)!=set(category_order) or not np.isfinite(d[["x","y"]]).all().all():
        raise ValueError("Every category needs finite embedding coordinates.")
    for track, values in tracks.items():
        if not set(d[track].dropna()).issubset(values) or d[track].isna().any():
            raise ValueError(f"Track {track} requires a palette for every observed value.")
    label_aliases = label_aliases or {}
    fig, (ax, leg) = plt.subplots(1,2,figsize=(8.45,6.82),
                                 gridspec_kw={"width_ratios":[4,1.18]},layout="constrained")
    xy=d[["x","y"]].to_numpy(dtype=float)
    xy=xy-(xy.min(axis=0)+xy.max(axis=0))/2
    radial=np.linalg.norm(xy,axis=1).max()
    if radial <=0:
        raise ValueError("Embedding coordinates cannot all coincide.")
    xy=xy / radial * .86
    span=360/len(category_order)
    gap=2.6
    for i,key in enumerate(category_order):
        z=d.category.eq(key).to_numpy()
        ax.scatter(xy[z,0],xy[z,1],s=3 if len(d)<12000 else 1.9,color=palette[key],lw=0,
                   alpha=.66,rasterized=True)
        t0=90-(i+1)*span+gap/2
        t1=90-i*span-gap/2
        ax.add_patch(Wedge((0,0),1.005,t0,t1,width=.030,facecolor=palette[key],edgecolor="none"))
        for j,(track,vcolors) in enumerate(tracks.items()):
            lt=t1
            balance=d.loc[z,track].value_counts(normalize=True).reindex(list(vcolors),fill_value=0)
            for value,frac in balance.items():
                if frac<=0:
                    continue
                end=lt-(t1-t0)*float(frac)
                ax.add_patch(Wedge((0,0),.965-j*.036,end,lt,width=.024,
                                   facecolor=vcolors[value],edgecolor="none"))
                lt=end
        angle=(t0+t1)/2
        rad=np.deg2rad(angle)
        rotation=(angle+90+180)%360-180
        if rotation > 90:
            rotation-=180
        elif rotation < -90:
            rotation+=180
        ax.text(1.072*np.cos(rad),1.072*np.sin(rad),label_aliases.get(key,key),
                ha="center",va="center",rotation=rotation,rotation_mode="anchor",fontsize=8.6)
    ax.set(xlim=(-1.18,1.18),ylim=(-1.18,1.18),aspect="equal")
    ax.axis("off")
    leg.axis("off")
    handles = []
    seen_count = 0
    for title,palette in tracks.items():
        handles.append(Line2D([],[],ls="",marker="",label=title))
        for value,color in palette.items():
            handles.append(Line2D([],[],marker="s",ls="",markerfacecolor=color,
                                  markeredgecolor="none",markersize=6,label=value))
            seen_count+=1
    if seen_count:
        legend=leg.legend(handles=handles,loc="center left",handletextpad=.5,handlelength=.9,
                          labelspacing=.48,borderaxespad=0)
        for label in legend.get_texts():
            if label.get_text() in tracks:
                label.set_fontweight("bold")
        leg.text(.0,.12,"Rings, outside to inside\n"+ "\n".join(["Cell category",*tracks]),
                 fontsize=7.8,transform=leg.transAxes,va="center")
    return fig
