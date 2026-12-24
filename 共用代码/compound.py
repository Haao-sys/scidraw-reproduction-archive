"""Composite and specialized views built on the reusable layouts."""
from io import BytesIO

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.stats import gaussian_kde

from comparisons import _long, enrichment, gsea, heatmap, upset, venn2, volcano
from measurements import composition, lollipop, ridgeline
from templates import HIGHER, LOWER, PALETTE, STYLE, forest_table


def _combine(figures, width=11.5, height=4.3, ratios=None):
    """Combine independently-scaled views. Composite PDF embeds panel rasters."""
    fig,axes=plt.subplots(1,len(figures),squeeze=False,figsize=(width,height),layout="constrained",
                          gridspec_kw={"width_ratios":ratios} if ratios else {})
    for a,source in zip(axes.flat,figures):
        image=BytesIO()
        source.savefig(image,format="png",dpi=265,bbox_inches="tight",pad_inches=.04)
        image.seek(0)
        with Image.open(image) as loaded:
            a.imshow(np.asarray(loaded.convert("RGB")))
        plt.close(source)
        a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def running_score_with_volcano(data, *, ranks):
    """Vertical volcano next to existing GSEA running values."""
    return _combine([volcano(data),gsea(ranks)],ratios=[1,1.15])


@mpl.rc_context(STYLE)
def circular_heatmap_sets(data, *, sets, mode="upset"):
    """Circular heatmap next to independent set-membership summary."""
    side=upset(sets) if mode=="upset" else venn2(sets)
    return _combine([heatmap(data,mode="circular"),side],width=11.5,height=5.4,ratios=[1,1.05])


@mpl.rc_context(STYLE)
def butterfly_violin(data):
    """Back-to-back value densities within each feature, with a common center line."""
    _long(data,["feature","group","value"])
    groups=list(data.group.drop_duplicates())
    features=list(data.feature.drop_duplicates())
    if len(groups)!=2:raise ValueError("The butterfly violin needs two groups.")
    fig,a=plt.subplots(figsize=(6.3,max(3.5,.65*len(features)+.9)),layout="constrained")
    for pos,feature in enumerate(features):
        d=data[data.feature.eq(feature)]
        for i,key in enumerate(groups):
            z=d.loc[d.group.eq(key),"value"].dropna().to_numpy()
            if len(z)<2 or np.ptp(z)==0:continue
            y=np.linspace(z.min(),z.max(),160)
            density=gaussian_kde(z)(y)
            # Distribution moves away from each facet baseline in opposite directions.
            x=pos+(1 if i else -1)*.44*density/density.max()
            color=(LOWER,HIGHER)[i]
            a.fill_betweenx(y,pos,x,color=color,alpha=.61,lw=.0,label=key if pos==0 else None)
            a.plot(x,y,color=color,lw=.67)
        a.axvline(pos,color=".77",lw=.48,zorder=-1)
    a.set(xticks=range(len(features)),xticklabels=features,ylabel="Measurement")
    a.legend()
    return fig


@mpl.rc_context(STYLE)
def circular_stems(data, *, mode="lollipop", group=None):
    """Ring-arranged numeric bars, lines with optional intervals, or lollipops."""
    _long(data,["label","value"])
    if data.label.duplicated().any():raise ValueError("Place at most one measurement at each angular position.")
    if not np.isfinite(data.value).all():raise ValueError("Radial positions require finite values.")
    fig,a=plt.subplots(figsize=(6.4,5.8),subplot_kw={"projection":"polar"},layout="constrained")
    n=len(data)
    theta=np.linspace(0,2*np.pi,n,endpoint=False)
    extent=max(np.ptp(data.value),.1)
    baseline=max(0.,-float(data.value.min()))+extent*.18
    y=data.value+baseline
    color=[PALETTE[i%len(PALETTE)] for i in range(n)]
    if mode=="line":
        a.plot(np.r_[theta,theta[0]],np.r_[y,y.iloc[0]],color=LOWER,lw=.95,marker="o",ms=3.2)
    elif mode=="bar":
        a.bar(theta,data.value,bottom=baseline,width=.69*2*np.pi/n,color=color,alpha=.70,lw=0)
    else:
        a.vlines(theta,baseline,y,color=color,lw=1.24)
        a.scatter(theta,y,color=color,s=22,lw=.3,edgecolor="#454545")
    if {"lower","upper"}.issubset(data):
        a.vlines(theta,baseline+data.lower,baseline+data.upper,color=".37",linewidth=.81,zorder=9)
    a.set_xticks(theta,data.label)
    a.set_yticks([])
    a.plot(np.linspace(0,2*np.pi,180),np.full(180,baseline),color=".43",lw=.65)
    a.set_theta_direction(-1)
    a.set_theta_offset(np.pi/2)
    return fig


@mpl.rc_context(STYLE)
def composition_and_dumbbell(data, *, effects):
    """Sample composition next to paired point estimates."""
    return _combine([composition(data),lollipop(effects,mode="dumbbell")],ratios=[1.2,1])


@mpl.rc_context(STYLE)
def ridges_and_effects(data, *, effects):
    """Distribution ridge plot and a signed effect bar panel."""
    return _combine([ridgeline(data,gradient=True),lollipop(effects,mode="bar")],ratios=[1.2,1])


@mpl.rc_context(STYLE)
def composition_with_pie(data, *, mode="dot"):
    """Composition display with a compact overall-composition pie inset."""
    fig=composition(data,mode=mode)
    a=fig.axes[0]
    counts=data.groupby("category",sort=False).value.sum()
    inset=a.inset_axes([.69,.59,.30,.37])
    inset.pie(counts,colors=[PALETTE[i%len(PALETTE)] for i in range(len(counts))],
              wedgeprops={"linewidth":.38,"edgecolor":"white"})
    return fig


@mpl.rc_context(STYLE)
def subgroup_forest(data, *, effect_label="Effect", interval_label="Effect [interval]", stat_label="P"):
    """One aligned point/interval table per subgroup."""
    _long(data,["group","label","n","estimate","minimum","maximum","stat"])
    figures=[forest_table(v,effect_label=effect_label,interval_label=interval_label,stat_label=stat_label)
             for _,v in data.groupby("group",sort=False)]
    for f,name in zip(figures,data.group.drop_duplicates()):
        f.suptitle(str(name),fontsize=10)
    return _combine(figures,width=max(7.5,5.7*len(figures)),height=4.5)


@mpl.rc_context(STYLE)
def nested_bars(data, *, xlabel="Feature", ylabel="Measurement"):
    """Two supplied quantities over a shared category order, with explicit dual-scale axes."""
    _long(data,["label","value","other"])
    x=np.arange(len(data))
    fig,a=plt.subplots(figsize=(max(5.6,.57*len(data)+1.4),4.25),layout="constrained")
    b=a.twinx()
    a.bar(x,data.value,color="#76A7C2",width=.65,alpha=.58,label="Value")
    b.bar(x,data.other,color="#D14A3E",width=.29,alpha=.75,label="Other")
    a.set(xticks=x,xticklabels=data.label,xlabel=xlabel,ylabel=ylabel)
    b.set_ylabel("Other")
    a.legend(loc="upper left");b.legend(loc="upper right")
    return fig
