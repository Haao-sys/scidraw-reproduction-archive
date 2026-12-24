"""Reusable comparison, expression and set-visualization layouts."""
from collections import Counter
from math import ceil
from textwrap import shorten

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, ConnectionPatch, Polygon, Rectangle, Wedge
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist

from templates import (
    HIGHER, LOWER, NEUTRAL, PALETTE, STRIP, STYLE, _colors, _log_probability, _require,
    _select_labels, _move_labels, volcano_and_terms,
)


def _long(frame, columns):
    _require(frame,columns)
    if frame.empty:
        raise ValueError("The plotting table is empty.")
    return frame


def _matrix(frame):
    _long(frame,["row","column","value"])
    if frame.duplicated(["row","column"]).any():
        raise ValueError("Each matrix coordinate must be unique.")
    return frame.pivot(index="row",columns="column",values="value").reindex(
        index=frame.row.unique(),columns=frame.column.unique())


def _finite_limit(a):
    finite=np.asarray(a,dtype=float)
    finite=finite[np.isfinite(finite)]
    if len(finite)==0:
        raise ValueError("No finite data values.")
    return max(abs(finite.min()),abs(finite.max()),1e-10)


def _shape_legend(ax,colors,title=None,**kw):
    handles=[Line2D([],[],marker="o",ls="",color=c,markersize=4.8,label=l) for l,c in colors.items()]
    ax.legend(handles=handles,title=title,**kw)


def _volcano_axis(ax, data, alpha, effect_cutoff, cutoff_mode):
    t=data.copy()
    t["score"]=_log_probability(t.q,"q")
    p0=-np.log10(alpha)
    if cutoff_mode=="hyperbolic":
        threshold=p0+effect_cutoff/np.maximum(np.abs(t.effect),1e-12)
        high=t.score.ge(threshold)
    else:
        high=t.q.lt(alpha)&t.effect.abs().ge(effect_cutoff)
    for mask, color, size in [(~high,NEUTRAL,5),(high&t.effect.lt(0),LOWER,11),(high&t.effect.ge(0),HIGHER,11)]:
        ax.scatter(t.loc[mask,"effect"],t.loc[mask,"score"],color=color,s=size,lw=0,
                   alpha=.68, rasterized=size==5)
    if cutoff_mode=="hyperbolic":
        x=np.linspace(.05,max(abs(t.effect.min()),abs(t.effect.max())),220)
        y=p0+effect_cutoff/x
        ax.plot(x,y,ls="--",color=".5",lw=.61)
        ax.plot(-x,y,ls="--",color=".5",lw=.61)
    else:
        ax.axhline(p0,color=".56",ls="--",lw=.65)
        if effect_cutoff>0:
            ax.axvline(-effect_cutoff,color=".56",ls="--",lw=.65)
            ax.axvline(effect_cutoff,color=".56",ls="--",lw=.65)
    ax.set_ylim(bottom=0,top=max(1.1*t.score.max(),p0*1.1))
    ax.set(xlabel=r"$\log_2$ fold change",ylabel=r"$-\log_{10}$ adjusted $P$")
    return t


@mpl.rc_context(STYLE)
def volcano(data, *, mode="linear", alpha=.05, effect_cutoff=0., top_labels=2, zoom=None,
            terms=None, inset=False):
    """Vertical volcano, optional absolute or curved cutoff, explicit zoom, and supplied enrichment inset."""
    _long(data,["effect","q"])
    if not 0<alpha<1 or effect_cutoff<0 or mode not in {"linear","hyperbolic"}:
        raise ValueError("Use 0 < alpha < 1, a nonnegative cutoff, and linear or hyperbolic mode.")
    if not np.isfinite(data.effect).all():
        raise ValueError("effect must be finite.")
    fig,ax=plt.subplots(figsize=(6.35,4.62),layout="constrained")
    t=_volcano_axis(ax,data,alpha,effect_cutoff,mode)
    scale=ax.get_ylim()[1]
    xlo,xhi=ax.get_xlim()
    _move_labels(ax,_select_labels(t,alpha,top_labels),"effect","score",scale*.075,
                 (.07*scale,.92*scale),.05*(xhi-xlo),"#333333")
    if zoom is not None:
        x0,x1,y0,y1=map(float,zoom)
        child=ax.inset_axes([.61,.12,.36,.35])
        _volcano_axis(child,data,alpha,effect_cutoff,mode)
        child.set(xlim=(x0,x1),ylim=(y0,y1),xlabel="",ylabel="")
        child.tick_params(labelsize=6)
        ax.indicate_inset_zoom(child,edgecolor=".42")
    if inset:
        if terms is None:
            raise ValueError("The volcano enrichment inset needs a terms table.")
        _require(terms,["term","q"])
        z=terms.nsmallest(4,"q").iloc[::-1]
        child=ax.inset_axes([.54,.53,.43,.36])
        child.barh(range(len(z)),_log_probability(z.q,"term q"),color="#76A7C2",height=.58)
        child.set_yticks(range(len(z)),[shorten(str(x),22,placeholder="…") for x in z.term],fontsize=6.3)
        child.set_xlabel(r"$-\log_{10}$ term FDR",fontsize=6.3)
        child.tick_params(labelsize=6,length=2)
    return fig


@mpl.rc_context(STYLE)
def heatmap(data, *, mode="standard", cmap="RdBu_r", second=None, row_clusters=False,
            col_clusters=False, title="", centered=True):
    """Rectangular, clustered, split-triangle, circular, or annotated heatmap."""
    t=_matrix(data)
    x=t.to_numpy(dtype=float)
    if mode not in {"standard","annotated","triangle","circular","table"}:
        raise ValueError("Unknown heatmap mode.")
    lim=_finite_limit(x)
    finite=x[np.isfinite(x)]
    if centered:
        norm=TwoSlopeNorm(0,-lim,lim)
    else:
        norm=Normalize(float(finite.min()),float(finite.max()) if np.ptp(finite)>0 else float(finite.min())+1)
    color=mpl.colormaps[cmap].with_extremes(bad="#E5E5E5")
    if mode=="circular":
        fig,a=plt.subplots(figsize=(6.5,6),subplot_kw={"projection":"polar"},layout="constrained")
        theta=np.linspace(.12,2*np.pi-.12,x.shape[1]+1)
        radius=np.arange(1,1+x.shape[0]+1)
        im=a.pcolormesh(theta,radius,x[::-1],cmap=color,norm=norm,shading="flat",
                        edgecolors="white",linewidth=.44)
        a.set_xticks((theta[:-1]+theta[1:])/2,t.columns)
        a.set_yticks([])
        a.grid(False)
        a.set_theta_direction(-1)
        a.set_theta_offset(np.pi/2)
        a.set_title(title,pad=23)
        for r,label in zip(radius[:-1]+.5,t.index[::-1]):
            a.text(0,r,str(label),ha="center",va="center",fontsize=7.5)
        fig.colorbar(im,ax=a,shrink=.62,pad=.10)
        return fig
    height=max(4.1,.22*t.shape[0]+1.45)
    width=max(5.35,.39*t.shape[1]+2.1)
    fig=plt.figure(figsize=(width,height),layout="constrained")
    grid=fig.add_gridspec(2,2,width_ratios=[.68 if row_clusters else .001,4.8],
                          height_ratios=[.66 if col_clusters else .001,4])
    a=fig.add_subplot(grid[1,1])
    row_order=np.arange(len(t))
    col_order=np.arange(len(t.columns))
    if row_clusters:
        rd=fig.add_subplot(grid[1,0])
        clean=np.where(np.isfinite(x),x,np.nanmedian(finite))
        if len(clean)>1:
            den=dendrogram(linkage(pdist(clean),"average"),orientation="left",no_labels=True,
                           color_threshold=0,above_threshold_color="#595959",ax=rd)
            row_order=np.array(den["leaves"])[::-1]
        rd.axis("off")
    if col_clusters:
        cd=fig.add_subplot(grid[0,1])
        clean=np.where(np.isfinite(x),x,np.nanmedian(finite))
        if clean.shape[1]>1:
            den=dendrogram(linkage(pdist(clean.T),"average"),no_labels=True,color_threshold=0,
                           above_threshold_color="#595959",ax=cd)
            col_order=np.array(den["leaves"])
        cd.axis("off")
    v=x[np.ix_(row_order,col_order)]
    if mode=="triangle":
        if second is None or not t.index.equals(pd.Index(t.columns)):
            raise ValueError("A split-triangle heatmap needs a square matrix and second matched matrix.")
        second = _matrix(second).reindex_like(t)
        y=second.to_numpy(dtype=float)[np.ix_(row_order,col_order)]
        vmax=max(_finite_limit(x),_finite_limit(y))
        norm=TwoSlopeNorm(0,-vmax,vmax)
        v=np.where(np.triu(np.ones_like(v,dtype=bool)),v,y)
    im=a.imshow(v,cmap=color,norm=norm,aspect="auto",interpolation="nearest")
    a.set_xticks(range(t.shape[1]),t.columns[col_order],rotation=52,ha="right")
    a.set_yticks(range(t.shape[0]),t.index[row_order])
    a.tick_params(length=0)
    if mode in {"annotated","table"}:
        annotations=None
        if "mark" in data:
            annotations=data.pivot(index="row",columns="column",values="mark").reindex_like(t).to_numpy()
        for row,col in zip(*np.where(np.isfinite(v))):
            marker=annotations[row_order[row],col_order[col]] if annotations is not None else ""
            cell=f"{v[row,col]:.2g}" if mode=="table" else ("" if pd.isna(marker) else str(marker))
            r,g,b,_=im.cmap(im.norm(v[row,col]))
            a.text(col,row,cell,ha="center",va="center",fontsize=7.4,
                   color="white" if (.2126*r+.7152*g+.0722*b)<.5 else "#252525")
    a.set_title(title)
    fig.colorbar(im,ax=a,shrink=.76,pad=.035)
    return fig


@mpl.rc_context(STYLE)
def upset(data, *, maximum_intersections=14, order=None, set_colors=None):
    """Exact intersections, top size bars, membership matrix and left-hand set sizes."""
    _long(data,["item","set"])
    levels=list(order or data["set"].drop_duplicates())
    d=data[data["set"].isin(levels)].drop_duplicates()
    sets=d.groupby("item",sort=False)["set"].agg(frozenset)
    counts=Counter(sets)
    combos=counts.most_common(maximum_intersections)
    if not combos:
        raise ValueError("At least one nonempty intersection is needed.")
    fig=plt.figure(figsize=(max(6,len(combos)*.45+2),3.75+len(levels)*.14),layout="constrained")
    g=fig.add_gridspec(2,2,width_ratios=[1.18,4],height_ratios=[1.7,1.22])
    a=fig.add_subplot(g[0,1]); b=fig.add_subplot(g[1,1],sharex=a); c=fig.add_subplot(g[1,0],sharey=b)
    xs=np.arange(len(combos))
    palette=_colors(levels,set_colors)
    heights=[n for _,n in combos]
    a.bar(xs,heights,width=.69,color=["#A1A1A1" if len(part)>1 else palette[next(iter(part))] for part,_ in combos])
    for pos,n in zip(xs,heights):
        a.text(pos,n,str(n),ha="center",va="bottom",fontsize=6.5)
    a.set_ylim(0,max(heights)*1.16)
    for j,key in enumerate(levels):
        b.axhspan(j-.49,j+.49,facecolor=palette[key],alpha=.10,lw=0,zorder=0)
    a.tick_params(axis="x",labelbottom=False,bottom=False)
    a.set_ylabel("Intersection size")
    for x,(parts,n) in enumerate(combos):
        y=np.array([i for i,k in enumerate(levels) if k in parts])
        b.scatter(np.full(len(levels),x),np.arange(len(levels)),s=13,color="#DCDCDC")
        b.vlines(x,y.min(),y.max(),color="#343434",lw=1.15)
        b.scatter(np.full(len(y),x),y,s=19,c=[palette[levels[j]] for j in y],
                  edgecolors="#595959",linewidths=.38,zorder=3)
    b.set(ylim=(len(levels)-.55,-.45),xticks=[],yticks=range(len(levels)))
    b.tick_params(axis="y",labelleft=False,left=False)
    b.spines[:].set_visible(False)
    c.barh(range(len(levels)),[d[d["set"].eq(l)].item.nunique() for l in levels],color="#76A7C2",height=.57)
    for row,patch in enumerate(c.patches):
        patch.set_color(palette[levels[row]])
    c.invert_xaxis()
    c.set(yticks=range(len(levels)),yticklabels=levels,xlabel="Set size")
    c.spines[["left","right","top"]].set_visible(False)
    return fig


@mpl.rc_context(STYLE)
def venn2(data, *, colors=(LOWER,HIGHER)):
    """Two-set membership diagram with explicit region counts; circle area is schematic."""
    _long(data,["item","set"])
    groups=list(data["set"].drop_duplicates())
    if len(groups)!=2:
        raise ValueError("The Venn template requires exactly two sets.")
    x,y=(set(data.loc[data["set"].eq(k),"item"]) for k in groups)
    fig,a=plt.subplots(figsize=(5.3,3.7),layout="constrained")
    for i,c in enumerate(colors):
        a.add_patch(Circle((-.42+.84*i,0),.8,facecolor=c,edgecolor=c,alpha=.37,lw=1.1))
    for pos,n in zip([-.68,0,.68],[len(x-y),len(x&y),len(y-x)]):
        a.text(pos,0,str(n),ha="center",va="center",fontsize=13)
    for pos,name in zip([-.55,.55],groups):
        a.text(pos,1.02,name,ha="center",va="center")
    a.set(xlim=(-1.42,1.42),ylim=(-.94,1.15),aspect="equal")
    a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def correlation(data, *, mode="pair-grid", features=None, cmap="RdBu_r"):
    """Pairwise scatter/histogram matrix or a clustered correlation matrix."""
    params=list(features or data.select_dtypes("number").columns)
    wide=data[params].apply(pd.to_numeric,errors="coerce")
    if len(params)<2:
        raise ValueError("Choose at least two quantitative variables.")
    if mode in {"heatmap","clustered"}:
        matrix=wide.corr(method="spearman").rename_axis("row",axis=0).rename_axis("column",axis=1)
        long=matrix.reset_index().melt(id_vars="row",var_name="column",value_name="value")
        return heatmap(long,cmap=cmap,row_clusters=mode=="clustered",col_clusters=mode=="clustered",
                       title="Spearman correlation")
    if len(params)>9:
        raise ValueError("Select up to nine variables for a pair grid.")
    n=len(params)
    fig,axs=plt.subplots(n,n,figsize=(1.32*n+.85,1.27*n+.75),layout="constrained",squeeze=False)
    for i,a_name in enumerate(params):
        for j,b_name in enumerate(params):
            a=axs[i,j]
            d=wide[[a_name,b_name]].dropna() if i!=j else wide[a_name].dropna()
            if i==j:
                a.hist(d,bins=16,color="#76A7C2",edgecolor="white",lw=.37)
            elif i>j:
                a.scatter(d[b_name],d[a_name],s=7,color=LOWER,lw=0,alpha=.48)
            else:
                corr=d[b_name].corr(d[a_name],method="spearman")
                shade=mpl.colormaps[cmap]((corr+1)/2) if np.isfinite(corr) else "#E1E1E1"
                a.set_facecolor(shade)
                a.text(.5,.5,"—" if not np.isfinite(corr) else f"{corr:.2f}",transform=a.transAxes,
                       ha="center",va="center",fontsize=11,
                       color="white" if abs(corr)>.58 else "#242424")
            a.set(xticks=[],yticks=[])
            if i==n-1:a.set_xlabel(b_name)
            if j==0:a.set_ylabel(a_name)
    return fig


@mpl.rc_context(STYLE)
def enrichment(data, *, mode="dot", x_label="Normalized enrichment score", top=12):
    """Effect dot/bubble, bar or significance-plus-hit-count enrichment layout."""
    _long(data,["term","effect","q","hits"])
    d=data.nsmallest(top,"q").copy()
    d["sig"]=_log_probability(d.q,"term q")
    d["short"]=d.term.map(lambda x:shorten(str(x),44,placeholder="…"))
    fig,a=plt.subplots(figsize=(7.2,max(3.1,.29*len(d)+1.1)),layout="constrained")
    y=np.arange(len(d))
    if mode in {"bars","dual"}:
        barx=d.sig if mode=="dual" else d.effect
        a.barh(y,barx,color=np.where(d.effect.lt(0),LOWER,HIGHER),height=.56,alpha=.74)
        if mode=="dual":
            b=a.twiny()
            b.plot(d.hits,y,color="#353535",marker="o",ms=3.2,lw=.72)
            b.set_xlabel("Hit count")
        a.set_xlabel(r"$-\log_{10}$ term FDR" if mode=="dual" else x_label)
    else:
        sizes=19+49*d.hits/max(d.hits.max(),1)
        im=a.scatter(d.effect,y,c=d.sig,s=sizes,cmap="Blues",edgecolor=".4",lw=.44)
        fig.colorbar(im,ax=a,pad=.03,shrink=.75,label=r"$-\log_{10}$ term FDR")
        a.set_xlabel(x_label)
    a.set(yticks=y,yticklabels=d.short)
    a.invert_yaxis()
    return fig


@mpl.rc_context(STYLE)
def gsea(data):
    """Plot saved enrichment scores, hit locations and an optional ranking-metric track."""
    _long(data,["rank","score","hit"])
    d=data.sort_values("rank")
    fig,axes=plt.subplots(3 if "metric" in d else 2,1,sharex=True,figsize=(7,4.5),
                           gridspec_kw={"height_ratios":[3,.62,1.0] if "metric" in d else [3,.62]},
                           layout="constrained")
    axes[0].plot(d["rank"],d.score,color="#25AB60",lw=1.3)
    axes[0].axhline(0,color=".58",lw=.65)
    axes[0].set_ylabel("Running enrichment score")
    axes[1].vlines(d.loc[d.hit.astype(bool),"rank"],0,1,color="#252525",lw=.7)
    axes[1].set(ylim=(0,1),yticks=[],ylabel="Hits")
    if "metric" in d:
        axes[2].fill_between(d["rank"],0,d.metric,color="#95ABC2",lw=0)
        axes[2].set_ylabel("Rank metric")
    axes[-1].set_xlabel("Gene rank")
    return fig
