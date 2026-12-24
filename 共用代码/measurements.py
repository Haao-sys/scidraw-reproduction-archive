"""Distribution, scatter, trend and composition layouts driven by tidy tables."""
from math import ceil

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Wedge
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

from comparisons import _long, _shape_legend
from templates import HIGHER, LOWER, PALETTE, STYLE, _colors, raincloud


def _groups(frame, name="group"):
    return list(frame[name].dropna().drop_duplicates()) if name in frame else ["All"]


def _subset(frame,key):
    return frame if "group" not in frame else frame[frame.group.eq(key)]


def _grid(count, max_cols=3, width=3.6, height=3.35):
    ncols=min(count,max_cols)
    nrows=ceil(count/ncols)
    return plt.subplots(nrows,ncols,squeeze=False,figsize=(width*ncols,height*nrows),layout="constrained")


@mpl.rc_context(STYLE)
def distribution(data, *, mode="box", value_label="Measurement", colors=None, facet=False):
    """Box, violin, paired box, sample points, descriptive mean ± SD, or cloud and rain."""
    _long(data,["group","value"])
    if mode=="raincloud" and not facet:
        return raincloud({g:x.value for g,x in data.groupby("group",sort=False)},
                         ylabel=value_label,colors=colors)
    if mode=="paired" and "pair" not in data:
        raise ValueError("Paired layouts require a pair column.")
    levels=_groups(data)
    pal=_colors(levels,colors)
    panes=list(data.facet.dropna().unique()) if facet and "facet" in data else [None]
    fig,axs=_grid(len(panes),width=max(3.5,.64*len(levels)+1.55))
    rng=np.random.default_rng(29)
    for a,pane in zip(axs.flat,panes):
        sub=data if pane is None else data[data.facet.eq(pane)]
        draw=sub.dropna(subset=["value"])
        for i,g in enumerate(levels):
            vs=draw.loc[draw.group.eq(g),"value"].to_numpy()
            if len(vs)==0:continue
            col=pal[g]
            if mode in {"violin","raincloud"} and np.ptp(vs)>0:
                parts=a.violinplot(vs,positions=[i],widths=.68,showextrema=False,
                                   side="high" if mode=="raincloud" else "both")
                parts["bodies"][0].set(facecolor=col,edgecolor=".35",alpha=.58,lw=.68)
            if mode in {"paired","box","violin","raincloud"}:
                a.boxplot(vs,positions=[i],widths=.14 if mode in {"violin","raincloud"} else .42,
                          manage_ticks=False,showfliers=False,patch_artist=True,
                          boxprops={"facecolor":"white","edgecolor":col},
                          medianprops={"color":"#242424"})
            if mode=="mean_sd":
                sd=vs.std(ddof=1) if len(vs)>1 else 0
                a.bar(i,vs.mean(),width=.52,color=col,alpha=.53)
                a.errorbar(i,vs.mean(),yerr=sd,color="#333333",lw=.8,capsize=2.5,fmt="none")
            sample=rng.choice(vs,min(320,len(vs)),replace=False)
            center=i-.19 if mode=="raincloud" else i
            a.scatter(center+rng.uniform(-.105,.105,len(sample)),sample,s=8,color=col,
                      lw=0,alpha=.43,rasterized=len(sample)>220,zorder=3)
        if mode=="paired":
            for _,block in draw.groupby("pair",sort=False):
                block=block.assign(position=block.group.map(dict(zip(levels,range(len(levels)))))).sort_values("position")
                if block.position.duplicated().any():
                    raise ValueError("A pair must be unique within each group and facet.")
                a.plot(block.position,block.value,color=".63",alpha=.63,lw=.55,zorder=0)
        a.set(xticks=range(len(levels)),xticklabels=levels,ylabel=value_label,title=pane or "")
        a.spines[["top","right"]].set_visible(False)
    for a in list(axs.flat)[len(panes):]:a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def scatter(data, *, x_label="X", y_label="Y", marginal="none", fit="none",
            colors=None, diagonal=False, zoom=None, equal=False, residual=False,
            ellipses=False, note=None):
    """Scatter/bubble, optional box or histogram margins, supplied errors, fitted line or zoom."""
    _long(data,["x","y"])
    levels=_groups(data)
    pal=_colors(levels,colors)
    if marginal not in {"none","hist","box"} or fit not in {"none","linear","log"}:
        raise ValueError("marginal must be none, hist, or box. fit must be none, linear, or log.")
    fig=plt.figure(figsize=(6.6,5.3 if marginal!="none" else 4.7),layout="constrained")
    if marginal!="none":
        g=fig.add_gridspec(2,2,width_ratios=[4,1.08],height_ratios=[1.08,4])
        a=fig.add_subplot(g[1,0]); top=fig.add_subplot(g[0,0],sharex=a); right=fig.add_subplot(g[1,1],sharey=a)
        top.tick_params(labelbottom=False)
        right.tick_params(labelleft=False)
    else:
        a=fig.add_subplot(111)
    if residual:
        if fit=="none":raise ValueError("A residual inset requires a fit.")
        inset=a.inset_axes([.57,.08,.40,.25])
        inset.axvline(0,color=".55",lw=.6)
        inset.set_xlabel("Residual",fontsize=7.5)
        inset.tick_params(labelsize=7,length=2)
    for i,gname in enumerate(levels):
        t=_subset(data,gname).dropna(subset=["x","y"]).sort_values("x")
        color=pal[gname]
        sizes=17 if "size" not in t else np.maximum(t["size"].to_numpy(dtype=float),0)*45+6
        a.scatter(t.x,t.y,color=color,s=sizes,alpha=.61,lw=.25,edgecolors=color,
                  marker=("o","^","s","D","P")[i%5],label=gname)
        if ellipses and len(t)>2:
            from matplotlib.patches import Ellipse
            cov=t[["x","y"]].cov().to_numpy()
            eig,vec=np.linalg.eigh(cov)
            if eig.min()>0:
                major=vec[:,1]
                angle=np.rad2deg(np.arctan2(major[1],major[0]))
                a.add_patch(Ellipse((t.x.mean(),t.y.mean()),4*np.sqrt(eig[1]),4*np.sqrt(eig[0]),
                                    angle=angle,facecolor="none",edgecolor=color,lw=.75))
        if "xerr" in t or "yerr" in t:
            a.errorbar(t.x,t.y,xerr=t["xerr"] if "xerr" in t else None,
                       yerr=t["yerr"] if "yerr" in t else None,fmt="none",ecolor=color,alpha=.5,lw=.65)
        if fit!="none" and len(t)>2:
            if fit=="log" and t.x.le(0).any():
                raise ValueError("Log fits need positive x values.")
            xx=np.log(t.x) if fit=="log" else t.x.to_numpy()
            if np.ptp(xx)>0:
                b,m=np.polynomial.polynomial.polyfit(xx,t.y,1)
                predicted=b+m*xx
                a.plot(t.x,predicted,color=color,lw=1.05)
                if residual:
                    inset.boxplot(t.y-predicted,positions=[i],
                                  orientation="horizontal",widths=.5,showfliers=False,manage_ticks=False)
        if marginal=="hist":
            top.hist(t.x,bins=19,alpha=.42,color=color,histtype="stepfilled",lw=.6)
            right.hist(t.y,bins=19,orientation="horizontal",alpha=.42,color=color,linewidth=.6)
        elif marginal=="box":
            top.boxplot(t.x,positions=[i],orientation="horizontal",widths=.48,manage_ticks=False,
                        showfliers=False,patch_artist=True,boxprops={"facecolor":color,"alpha":.48})
            right.boxplot(t.y,positions=[i],orientation="vertical",widths=.48,manage_ticks=False,
                          showfliers=False,patch_artist=True,boxprops={"facecolor":color,"alpha":.48})
            top.scatter(t.x,np.full(len(t),i),color="#333333",s=3.2,alpha=.45,lw=0)
            right.scatter(np.full(len(t),i),t.y,color="#333333",s=3.2,alpha=.45,lw=0)
            top.set_yticks(range(len(levels)),levels,fontsize=7.0)
            right.set_xticks([])
    if note:
        if marginal=="none":
            a.text(.96,.97,note,transform=a.transAxes,ha="right",va="top",fontsize=8)
        else:
            q=fig.add_subplot(g[0,1])
            q.text(.5,.5,note,transform=q.transAxes,ha="center",va="center",fontsize=7.7,wrap=True)
            q.axis("off")
    if diagonal:
        both=np.concatenate([data.x.dropna().to_numpy(),data.y.dropna().to_numpy()])
        lo,hi=min(both),max(both)
        a.plot([lo,hi],[lo,hi],color=".47",ls="--",lw=.72,zorder=1)
    if zoom is not None:
        child=a.inset_axes([.6,.08,.36,.36])
        for k,c in pal.items():
            t=_subset(data,k)
            child.scatter(t.x,t.y,color=c,s=5,lw=0,alpha=.65)
        child.set(xlim=zoom[:2],ylim=zoom[2:])
        child.tick_params(labelsize=6,length=2)
        a.indicate_inset_zoom(child,edgecolor=".55")
    if equal:a.set_aspect("equal",adjustable="box")
    a.set(xlabel=x_label,ylabel=y_label)
    if len(levels)>1:a.legend(loc="best")
    return fig


@mpl.rc_context(STYLE)
def trend(data, *, bands=False, smooth=False, mode="line", facet=False,
          x_label="Position", y_label="Measurement", colors=None):
    """Grouped or faceted trajectories with supplied bands, error bars, and optional bars."""
    _long(data,["x","y"])
    levels=_groups(data)
    pal=_colors(levels,colors)
    parts=list(data.facet.drop_duplicates()) if facet and "facet" in data else [None]
    fig,axs=_grid(len(parts),width=5.3,height=3.5)
    for a,part in zip(axs.flat,parts):
        pane=data if part is None else data[data.facet.eq(part)]
        for i,key in enumerate(levels):
            sub=_subset(pane,key)
            color=pal[key]
            lines=sub.groupby("sample",sort=False) if "sample" in sub else [(None,sub)]
            for j,(_,t) in enumerate(lines):
                t=t.sort_values("x")
                if t.empty:continue
                if mode=="bar-line":
                    a.bar(t.x,t.y,color=color,alpha=.23,width=.55)
                if bands and {"lower","upper"}.issubset(t):
                    if mode=="errors":
                        a.errorbar(t.x,t.y,yerr=[t.y-t.lower,t.upper-t.y],fmt="none",ecolor=color,lw=.75,capsize=2.2)
                    else:
                        a.fill_between(t.x,t.lower,t.upper,color=color,alpha=.18)
                if smooth and len(t)>3 and t.x.is_unique:
                    from scipy.interpolate import PchipInterpolator
                    xs=np.linspace(t.x.min(),t.x.max(),180)
                    a.plot(xs,PchipInterpolator(t.x,t.y)(xs),color=color,lw=1.05)
                    a.scatter(t.x,t.y,color=color,s=13,alpha=.7,label=key if j==0 else None)
                else:
                    a.plot(t.x,t.y,color=color,marker="o",ms=3.3,alpha=.76,label=key if j==0 else None)
        a.set(xlabel=x_label,ylabel=y_label,title=part or "")
    if len(levels)>1:axs.flat[0].legend()
    for a in list(axs.flat)[len(parts):]:a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def ridgeline(data, *, value_label="Measurement", colors=None, facet=False, gradient=False):
    """Overlapping kernel density ridges by group, with an optional facet grid."""
    _long(data,["group","value"])
    groups=_groups(data)
    pal=_colors(groups,colors)
    panes=list(data.facet.drop_duplicates()) if facet and "facet" in data else [None]
    fig,axs=_grid(len(panes),width=5.8,height=max(3.4,.43*len(groups)+1))
    vals=data.value.dropna()
    step=max((vals.max()-vals.min())*.065,.01)
    xx=np.linspace(vals.min()-step,vals.max()+step,240)
    for a,pane in zip(axs.flat,panes):
        sub=data if pane is None else data[data.facet.eq(pane)]
        for i,key in enumerate(groups):
            s=sub.loc[sub.group.eq(key),"value"].dropna().to_numpy()
            if len(s)<2 or np.ptp(s)==0:continue
            den=gaussian_kde(s)(xx)
            yy=den/den.max()*1.12
            if gradient:
                cmap=mpl.colormaps["Blues"]
                for j in range(0,len(xx)-1,4):
                    end=min(len(xx),j+5)
                    a.fill_between(xx[j:end],i,i+yy[j:end],color=cmap(.25+.60*j/len(xx)),lw=0,alpha=.84)
            else:
                a.fill_between(xx,i,i+yy,color=pal[key],lw=0,alpha=.55)
            a.plot(xx,i+yy,color=pal[key],lw=.66)
        a.set(yticks=range(len(groups)),yticklabels=groups,xlabel=value_label,title=pane or "")
        a.spines[["left","top","right"]].set_visible(False)
    for a in list(axs.flat)[len(panes):]:a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def density(data, *, mode="filled", x_label="X", y_label="Y"):
    """Bivariate density contours, optionally accompanied by marginal histograms."""
    _long(data,["x","y"])
    z=data[["x","y"]].dropna().to_numpy().T
    if z.shape[1]<3 or np.linalg.matrix_rank(np.cov(z))<2:
        raise ValueError("Bivariate density requires at least three non-collinear observations.")
    xx,yy=np.mgrid[z[0].min():z[0].max():70j,z[1].min():z[1].max():70j]
    score=gaussian_kde(z)(np.vstack([xx.ravel(),yy.ravel()])).reshape(xx.shape)
    fig=plt.figure(figsize=(6,5),layout="constrained")
    if mode=="marginal":
        grid=fig.add_gridspec(2,2,width_ratios=[4,1],height_ratios=[1,4])
        a=fig.add_subplot(grid[1,0]); b=fig.add_subplot(grid[0,0],sharex=a); c=fig.add_subplot(grid[1,1],sharey=a)
        b.hist(z[0],bins=22,color="#76A7C2"); c.hist(z[1],bins=22,color="#76A7C2",orientation="horizontal")
        b.tick_params(labelbottom=False); c.tick_params(labelleft=False)
    else:
        a=fig.add_subplot(111)
    artist=(a.contour if mode=="contour" else a.contourf)(xx,yy,score,levels=8,cmap="Blues")
    a.set(xlabel=x_label,ylabel=y_label)
    fig.colorbar(artist,ax=a,shrink=.72,label="Density")
    return fig


@mpl.rc_context(STYLE)
def composition(data, *, mode="stacked", facet=False, normalize=True, colors=None):
    """Stacked bars, bubbles, bipolar stacks and radial stacked bars from sample/category values."""
    _long(data,["sample","category","value"])
    if data.value.lt(0).any():
        raise ValueError("Composition values must be nonnegative.")
    names=list(data.category.drop_duplicates())
    pal=_colors(names,colors)
    panes=list(data.facet.drop_duplicates()) if facet and "facet" in data else [None]
    if mode in {"radial","inward"}:
        fig,axs=plt.subplots(1,len(panes),figsize=(6.45*len(panes),5.65),
                             squeeze=False,subplot_kw={"projection":"polar"},layout="constrained")
    else:
        fig,axs=_grid(len(panes),width=6.0,height=4.1)
    for a,pane in zip(axs.flat,panes):
        frame=data if pane is None else data[data.facet.eq(pane)]
        v=frame.pivot_table(index="sample",columns="category",values="value",aggfunc="sum",fill_value=0)
        v=v.reindex(index=frame["sample"].drop_duplicates(),columns=names,fill_value=0)
        if normalize:
            total=v.sum(axis=1)
            v=v.div(total.where(total.ne(0)),axis=0)*100
        ix=np.arange(len(v))
        if mode=="dot":
            for j,k in enumerate(names):
                a.scatter(ix,np.repeat(j,len(ix)),s=3+v[k].fillna(0)*2,color=pal[k],alpha=.73,lw=0)
            a.set(yticks=range(len(names)),yticklabels=names)
        elif mode=="butterfly":
            if "group" not in frame:
                raise ValueError("Butterfly bars need a group column with exactly two labels.")
            group=frame[["sample","group"]].drop_duplicates().set_index("sample").reindex(v.index).group
            sides=list(group.drop_duplicates())
            if len(sides)!=2:raise ValueError("Butterfly bars require exactly two groups.")
            sign=np.where(group.eq(sides[0]),-1,1)
            bottom=np.zeros(len(v))
            for key in names:
                val=v[key].fillna(0).to_numpy()*sign
                a.barh(ix,val,left=bottom,color=pal[key],height=.6,lw=0)
                bottom+=val
            a.axvline(0,color=".5",lw=.66)
            a.set(yticks=ix,yticklabels=v.index,xlabel="Composition (%)" if normalize else "Value")
        else:
            radial=mode in {"radial","inward"}
            xs=2*np.pi*ix/max(len(ix),1) if radial else ix
            bottom=np.zeros(len(v))
            for k in names:
                y=v[k].fillna(0).to_numpy()
                width=.74*2*np.pi/max(len(ix),1) if radial else .67
                a.bar(xs,y,bottom=bottom,color=pal[k],width=width,lw=0)
                bottom+=y
            if mode=="inward":a.set_ylim(max(bottom)*1.05,0)
            if not radial:a.set_ylabel("Composition (%)" if normalize else "Value")
            ix=xs
        if mode!="butterfly":
            a.set_xticks(ix,v.index,rotation=38 if mode not in {"radial","inward"} else 0,ha="right")
        if pane is not None:a.set_title(pane)
    if mode!="dot":
        _shape_legend(axs.flat[0],pal,loc="center left",bbox_to_anchor=(1.01,.5))
    for a in list(axs.flat)[len(panes):]:a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def ternary(data, *, components=("A","B","C"), colors=None):
    """Three-component proportions on a reference triangle."""
    _long(data,list(components))
    v=data[list(components)].to_numpy(dtype=float)
    if not np.isfinite(v).all() or (v<0).any() or (v.sum(axis=1)<=0).any():
        raise ValueError("Three-component data must be finite, nonnegative with positive totals.")
    vertices=np.array([[0,0],[1,0],[.5,np.sqrt(3)/2]])
    x=(v/v.sum(axis=1)[:,None])@vertices
    colors=_colors(_groups(data),colors)
    fig,a=plt.subplots(figsize=(5.8,5.05),layout="constrained")
    for s in np.linspace(.2,.8,4):
        for i in range(3):
            x0=vertices[i]*s+vertices[(i+1)%3]*(1-s)
            x1=vertices[i]*s+vertices[(i+2)%3]*(1-s)
            a.plot([x0[0],x1[0]],[x0[1],x1[1]],color=".87",lw=.55)
    a.add_patch(Polygon(vertices,closed=True,fill=False,lw=.85,color=".27"))
    for key,col in colors.items():
        mask=data.group.eq(key).to_numpy() if "group" in data else np.ones(len(data),dtype=bool)
        a.scatter(x[mask,0],x[mask,1],color=col,s=19,alpha=.67,lw=0,label=key)
    for point,name,shift in zip(vertices,components,[[-.035,-.04],[.03,-.04],[0,.04]]):
        a.text(*(point+shift),name,ha="center",va="center")
    if len(colors)>1:a.legend(loc="upper right")
    a.set(xlim=(-.10,1.1),ylim=(-.075,.94),aspect="equal")
    a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def radar(data, *, facet=False, polygons=True, colors=None):
    """Polygonal or polar group profiles, with native optional facets."""
    _long(data,["axis","group","value"])
    levels=_groups(data)
    pal=_colors(levels,colors)
    ring=list(data.axis.drop_duplicates())
    if len(ring)<3:raise ValueError("Radar profiles require at least three axes.")
    panes=list(data.facet.drop_duplicates()) if facet and "facet" in data else [None]
    fig,axs=plt.subplots(1,len(panes),squeeze=False,figsize=(4.6*len(panes),4.23),
                         subplot_kw={"projection":"polar"},layout="constrained")
    theta=np.linspace(0,2*np.pi,len(ring),endpoint=False)
    for a,pane in zip(axs.flat,panes):
        sub=data if pane is None else data[data.facet.eq(pane)]
        d=sub.pivot(index="axis",columns="group",values="value").reindex(ring)
        for g,color in pal.items():
            if g not in d:continue
            vx=d[g].to_numpy()
            a.plot(np.r_[theta,theta[0]],np.r_[vx,vx[0]],color=color,marker="o",ms=2.6,label=g)
            a.fill(np.r_[theta,theta[0]],np.r_[vx,vx[0]],color=color,alpha=.13)
        a.set_xticks(theta,ring)
        if polygons:
            a.yaxis.grid(False)
            for r in a.get_yticks():
                a.plot(np.r_[theta,theta[0]],np.repeat(r,len(theta)+1),color=".83",lw=.56,zorder=0)
        if pane is not None:a.set_title(pane,pad=18)
    axs[0,0].legend(loc="upper left",bbox_to_anchor=(1.0,1.09))
    return fig


@mpl.rc_context(STYLE)
def manhattan(data, *, alpha=.05, chromosome_label="Contig or taxon"):
    """Manhattan-style significance by position and group, with alternating group colors."""
    _long(data,["chromosome","position","q"])
    from templates import _log_probability
    fig,a=plt.subplots(figsize=(9.2,4.0),layout="constrained")
    xmax=0
    ticks=[]
    labels=[]
    t=data.copy()
    t["y"]=_log_probability(t.q,"q")
    for i,(k,z) in enumerate(t.groupby("chromosome",sort=False)):
        x=z.position+max(1,xmax)
        a.scatter(x,z.y,s=8,color=PALETTE[i%len(PALETTE)],alpha=.7,lw=0,rasterized=True)
        labels.append(k)
        ticks.append(float((x.min()+x.max())/2))
        xmax=x.max()+max(float(z.position.max()*.02),1)
    a.axhline(-np.log10(alpha),color=".43",ls="--",lw=.7)
    a.set(xticks=ticks,xticklabels=labels,xlabel=chromosome_label,ylabel=r"$-\log_{10}$ adjusted $P$")
    return fig


@mpl.rc_context(STYLE)
def lollipop(data, *, mode="lollipop", x_label="Effect", colors=(LOWER,HIGHER)):
    """Horizontal lollipops, dumbbells and paired effect markers."""
    _long(data,["label","value"])
    if mode=="dumbbell":_long(data,["other"])
    d=data.sort_values("value").reset_index(drop=True)
    fig,a=plt.subplots(figsize=(6.65,max(3,len(d)*.29+1.05)),layout="constrained")
    y=np.arange(len(d))
    if mode=="dumbbell":
        a.hlines(y,d.value,d.other,color=".65",lw=.92)
        a.scatter(d.value,y,s=24,color=colors[0],label="Value")
        a.scatter(d.other,y,s=24,color=colors[1],label="Other")
        a.legend()
    else:
        co=np.where(d.value.lt(0),colors[0],colors[1])
        if mode=="bar":
            a.barh(y,d.value,color=co,height=.57)
        else:
            a.hlines(y,0,d.value,color=co,lw=1.03)
            a.scatter(d.value,y,s=26,color=co)
        a.axvline(0,color=".59",lw=.64)
    a.set(yticks=y,yticklabels=d.label,xlabel=x_label)
    return fig
