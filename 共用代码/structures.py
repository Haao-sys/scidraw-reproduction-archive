"""Network, flow, phylogenetic tree, spatial and clinical-track layouts."""
from collections import defaultdict

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle, Wedge
import numpy as np
import pandas as pd

from comparisons import _long, _shape_legend
from templates import HIGHER, LOWER, PALETTE, STYLE, _colors


@mpl.rc_context(STYLE)
def network(data, *, mode="network", positions=None, genes=None):
    """Connection network, chord view, or volcano plus a supplied enrichment network."""
    _long(data,["source","target","weight"])
    if mode not in {"network","chord","outer-bars","outer-dots","volcano-network"}:
        raise ValueError("Unknown network layout.")
    w=data.weight.to_numpy(dtype=float)
    if not np.isfinite(w).all():
        raise ValueError("Network weights must be finite.")
    nodes=list(dict.fromkeys(data.source.tolist()+data.target.tolist()))
    angles=np.linspace(0,2*np.pi,len(nodes),endpoint=False)
    default=pd.DataFrame({"node":nodes,"x":np.cos(angles),"y":np.sin(angles)})
    xy=default.set_index("node")
    if positions is not None:
        _long(positions,["node","x","y"])
        xy=positions.set_index("node").reindex(nodes)
        if not np.isfinite(xy[["x","y"]]).all().all():
            raise ValueError("Positions must cover every node with finite coordinates.")
    if mode=="volcano-network":
        from comparisons import _volcano_axis
        if genes is None:raise ValueError("Supply a genes table for the volcano panel.")
        fig,(vol,a)=plt.subplots(1,2,figsize=(11,5.4),layout="constrained")
        _volcano_axis(vol,genes,.05,0,"linear")
        vol.set_title("Differential expression")
    else:
        fig,a=plt.subplots(figsize=(6.3,5.4),layout="constrained")
    scale=max(np.max(np.abs(w)),1e-9)
    for row in data.itertuples():
        p=xy.loc[row.source,["x","y"]].to_numpy(dtype=float)
        q=xy.loc[row.target,["x","y"]].to_numpy(dtype=float)
        c=LOWER if row.weight<0 else "#D14A3E"
        rad=.18 if mode!="network" else .66
        path=Path([p,p*rad,q*rad,q],[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4])
        a.add_patch(PathPatch(path,facecolor="none",edgecolor=c,lw=.45+3.5*abs(row.weight)/scale,alpha=.36))
    strength=data.assign(magnitude=np.abs(w)).groupby("source").magnitude.sum().add(
        data.assign(magnitude=np.abs(w)).groupby("target").magnitude.sum(),fill_value=0).reindex(nodes,fill_value=0)
    for i,node in enumerate(nodes):
        p=xy.loc[node,["x","y"]].to_numpy(dtype=float)
        c=PALETTE[i%len(PALETTE)]
        a.scatter(*p,color=c,s=24+86*strength.loc[node]/max(strength.max(),1e-9),
                  lw=.6,edgecolor="white",zorder=3)
        shift=p/max(np.linalg.norm(p),.15)*.14
        if mode in {"outer-bars","outer-dots"}:
            step=p/max(np.linalg.norm(p),.15)
            e=p+step*(.08+.21*strength.loc[node]/max(strength.max(),1e-9))
            if mode=="outer-bars":
                a.plot([p[0],e[0]],[p[1],e[1]],color=c,lw=3.5,zorder=3)
            else:
                a.scatter(*e,color=c,s=22,zorder=3)
            shift=e-p+step*.13
        a.text(*(p+shift),node,ha="center",va="center",fontsize=8.0,zorder=5)
    a.autoscale_view()
    a.margins(.18)
    a.set_aspect("equal")
    a.axis("off")
    return fig


@mpl.rc_context(STYLE)
def alluvial(data, *, step_labels=None, colors=None, mode="sankey"):
    """Flow between ordered layers. stage marks the source layer, starting at zero."""
    _long(data,["stage","source","target","weight"])
    if not np.isfinite(data.weight).all() or data.weight.le(0).any():
        raise ValueError("Flow weights must be finite and positive.")
    order=sorted(data.stage.unique().tolist())
    if order!=list(range(len(order))):
        raise ValueError("Source stages must be consecutive integers beginning at zero.")
    d=data.groupby(["stage","source","target"],sort=False,as_index=False).weight.sum()
    left=d.groupby(["stage","source"],sort=False).weight.sum()
    right=d.assign(stage=d.stage+1).groupby(["stage","target"],sort=False).weight.sum()
    left.index=left.index.set_names(["stage","name"])
    right.index=right.index.set_names(["stage","name"])
    heights=pd.concat([left,right],axis=1).max(axis=1)
    scale=heights.groupby(level=0).sum().max()
    names=list(dict.fromkeys(d.source.tolist()+d.target.tolist()))
    pal=_colors(names,colors or {s:PALETTE[i%len(PALETTE)] for i,s in enumerate(names)})
    fig,a=plt.subplots(figsize=(max(6,2*len(order)+2),4.8),layout="constrained")
    base={}
    for level,t in heights.groupby(level=0,sort=True):
        y=0
        for (_,name),val in t.items():
            h=.80*val/scale
            base[level,name]=y
            a.add_patch(Rectangle((level-.052,y),.104,h,facecolor=pal[name],lw=0))
            align="right" if level==0 else "left"
            side=-.073 if level==0 else .073
            a.text(level+side,y+h*.50,name,fontsize=8.2,ha=align,va="center")
            y+=h+.035
    advance_l=defaultdict(float);advance_r=defaultdict(float)
    for row in d.itertuples():
        i=int(row.stage)
        akey=(i,row.source); bkey=(i+1,row.target)
        ya=base[akey]+advance_l[akey]; yb=base[bkey]+advance_r[bkey]
        h=.80*row.weight/scale
        advance_l[akey]+=h; advance_r[bkey]+=h
        x=i+.052;u=i+1-.052
        delta=(.47 if mode=="sankey" else .29)*(u-x)
        v=[(x,ya),(x+delta,ya),(u-delta,yb),(u,yb),(u,yb+h),
           (u-delta,yb+h),(x+delta,ya+h),(x,ya+h),(x,ya)]
        codes=[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.LINETO,
               Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.CLOSEPOLY]
        a.add_patch(PathPatch(Path(v,codes),facecolor=pal[row.source],alpha=.29,edgecolor="none"))
    a.autoscale_view()
    a.margins(.14)
    a.set(yticks=[],xticks=range(len(order)+1),xticklabels=step_labels or [f"Step {i+1}" for i in range(len(order)+1)])
    a.spines[:].set_visible(False)
    return fig


@mpl.rc_context(STYLE)
def tree_tracks(data, *, tips=None, heatmap=True, bars=False, cmap="Blues", radial=False):
    """Rooted tree from an existing edge list, with aligned tip heatmap and quantity tracks."""
    _long(data,["parent","child","length"])
    if data.child.duplicated().any() or data.length.lt(0).any() or not np.isfinite(data.length).all():
        raise ValueError("Children need unique parents and branch lengths must be finite and nonnegative.")
    roots=set(data.parent)-set(data.child)
    if len(roots)!=1:
        raise ValueError("Supply a single rooted tree.")
    children={key:list(zip(z.child,z.length)) for key,z in data.groupby("parent",sort=False)}
    root=next(iter(roots))
    reached=set();leaf_names=[];points={}
    def visit(node,x):
        if node in reached:
            raise ValueError("A cycle appears in the supplied tree.")
        reached.add(node)
        desc=children.get(node,[])
        if not desc:
            y=len(leaf_names)
            leaf_names.append(node)
        else:
            ys=[visit(k,x+length) for k,length in desc]
            y=(ys[0]+ys[-1])/2
        points[node]=(x,y)
        return y
    visit(root,0)
    if len(reached)!=len(set(data.parent)|set(data.child)):
        raise ValueError("All nodes must be reachable from the root.")
    if radial:
        fig,a=plt.subplots(figsize=(6.7,6.0),subplot_kw={"projection":"polar"},layout="constrained")
        usable=2*np.pi-.52
        step=usable/len(leaf_names)
        center=lambda y:.31+(y+.5)*step
        max_depth=max(x for x,y in points.values())
        radius=lambda x:.19+.69*x/max(max_depth,1e-9)
        for parent,child in data[["parent","child"]].itertuples(index=False):
            px,py=points[parent];cx,cy=points[child]
            arc=np.linspace(center(py),center(cy),32)
            a.plot(arc,np.full_like(arc,radius(px)),color="#414141",lw=.61)
            a.plot([center(cy),center(cy)],[radius(px),radius(cx)],color="#414141",lw=.61)
        ends=np.array([center(i) for i in range(len(leaf_names))])
        border=1.0
        if tips is not None:
            _long(tips,["tip"])
            t=tips.set_index("tip").reindex(leaf_names)
            if heatmap:
                h=t.select_dtypes("number").drop(columns="bar",errors="ignore")
                if h.empty:
                    raise ValueError("Tip heatmap needs numeric columns in the tips table.")
                levels=np.linspace(1,1+.059*h.shape[1],h.shape[1]+1)
                angular=np.linspace(.31,.31+usable,len(leaf_names)+1)
                m=a.pcolormesh(angular,levels,h.to_numpy().T,cmap=cmap,shading="flat",
                               linewidth=.28,edgecolor="white")
                a.text(.09,np.mean(levels),"Tip scores",ha="center",va="center",fontsize=7.5)
                fig.colorbar(m,ax=a,shrink=.56,pad=.055)
                border=levels[-1]+.027
            if bars:
                value=t["bar"].fillna(0).to_numpy()
                if (value<0).any():raise ValueError("Radial bar values must be nonnegative.")
                a.bar(ends,.26*value/max(value.max(),1e-9),bottom=border,width=.71*step,
                      color="#3977AE",lw=0)
                border+=.29
        for angle,label in zip(ends,leaf_names):
            degrees=np.rad2deg(angle)%360
            rotate=90-degrees if degrees<=180 else 270-degrees
            a.text(angle,border+.065,label,ha="center",va="center",rotation=rotate,
                   rotation_mode="anchor",fontsize=7.7 if len(leaf_names)<28 else 6.2)
        a.set(theta_direction=-1,theta_offset=np.pi/2,ylim=(0,border+.21),xticks=[],yticks=[])
        a.spines["polar"].set_visible(False)
        a.grid(False)
        return fig
    extras=int(tips is not None and heatmap)+int(tips is not None and bars)
    widths=[3.1]+[2.4]*extras
    fig,axes=plt.subplots(1,len(widths),figsize=(sum(widths)+1.2,max(3.6,.30*len(leaf_names)+1.2)),
                           squeeze=False,sharey=True,gridspec_kw={"width_ratios":widths},layout="constrained")
    a=axes[0,0]
    dx=.035*max(abs(x) for x,y in points.values()) or .035
    for p,child,length in data[["parent","child","length"]].itertuples(index=False):
        xp,yp=points[p]; xc,yc=points[child]
        a.plot([xp,xp,xc],[yp,yc,yc],color="#363636",lw=.74)
    for name in leaf_names:
        x,y=points[name]
        a.text(x+dx,y,name,va="center",ha="left",fontsize=8)
    a.margins(x=.19)
    a.set(ylim=(len(leaf_names)-.45,-.55),yticks=[],xlabel="Branch length")
    a.spines[["top","right","left"]].set_visible(False)
    if tips is not None:
        _long(tips,["tip"])
        t=tips.set_index("tip").reindex(leaf_names)
        slot=1
        if heatmap:
            h=t.select_dtypes("number").drop(columns="bar",errors="ignore")
            if h.empty:raise ValueError("Tip heatmap needs numeric columns in the tips table.")
            b=axes[0,slot];slot+=1
            im=b.imshow(h.to_numpy(),aspect="auto",origin="upper",cmap=cmap,interpolation="nearest")
            b.set_xticks(range(h.shape[1]),h.columns,rotation=47,ha="right")
            b.set(yticks=[])
            fig.colorbar(im,ax=b,shrink=.75,pad=.03)
        if bars:
            b=axes[0,slot]
            b.barh(np.arange(len(t)),t["bar"],color="#76A7C2",height=.65)
            b.set(xlabel="Tip value",yticks=[])
    return fig


@mpl.rc_context(STYLE)
def spatial_pies(data, *, x_label="X", y_label="Y", facet=False, boundaries=None, pie=True):
    """Coordinate points or per-point composition pies, with optional supplied boundary lines."""
    _long(data,["site","x","y","category","value"])
    groups=list(data.category.drop_duplicates())
    palette=_colors(groups,None)
    panes=list(data.facet.drop_duplicates()) if facet and "facet" in data else [None]
    fig,axs=plt.subplots(1,len(panes),squeeze=False,figsize=(5.4*len(panes),4.3),layout="constrained")
    for a,pane in zip(axs.flat,panes):
        d=data if pane is None else data[data.facet.eq(pane)]
        if d.value.lt(0).any():
            raise ValueError("Spatial composition weights must be nonnegative.")
        span=max(d.x.max()-d.x.min(),d.y.max()-d.y.min(),1)
        for _,z in d.groupby("site"):
            if len(z[["x","y"]].drop_duplicates())>1:
                raise ValueError("A site must have one coordinate pair within a panel.")
            frac=z.groupby("category").value.sum()
            total=frac.sum()
            if total<=0:continue
            xy=(z.x.iat[0],z.y.iat[0])
            if pie:
                last=0
                radius=.038*span
                for c,v in frac.items():
                    end=last+360*v/total
                    a.add_patch(Wedge(xy,radius,last,end,facecolor=palette[c],edgecolor="white",lw=.35))
                    last=end
            else:
                a.scatter(*xy,c=palette[frac.idxmax()],s=18,lw=0)
        if boundaries is not None:
            _long(boundaries,["segment","x","y"])
            for _,z in boundaries.groupby("segment",sort=False):
                a.plot(z.x,z.y,color=".66",lw=.61,zorder=0)
        a.set(xlabel=x_label,ylabel=y_label,title=pane or "",aspect="equal")
        a.autoscale_view()
        a.margins(.12)
    _shape_legend(axs[0,0],palette,loc="center left",bbox_to_anchor=(1,.5))
    return fig


@mpl.rc_context(STYLE)
def swimmer(data, *, xlabel="Time", colors=None):
    """Sample-level intervals with optional event times and rightward ongoing arrows."""
    _long(data,["subject","start","end","group"])
    if data.start.gt(data.end).any():
        raise ValueError("Start may not exceed end.")
    subjects=list(data.groupby("subject").end.max().sort_values(ascending=False).index)
    rows={key:i for i,key in enumerate(subjects)}
    palette=_colors(list(data.group.drop_duplicates()),colors)
    fig,a=plt.subplots(figsize=(7.2,max(3.3,len(subjects)*.25+1.1)),layout="constrained")
    for r in data.itertuples():
        y=rows[r.subject]
        c=palette[r.group]
        a.barh(y,r.end-r.start,left=r.start,color=c,height=.53,alpha=.73)
        event=getattr(r,"event_at",np.nan)
        if np.isfinite(event):
            a.scatter(event,y,c="#2D2D2D",s=27,marker="D",lw=.4,edgecolor="white",zorder=3)
        ongoing=getattr(r,"ongoing",False)
        if ongoing:
            a.annotate("",(r.end,y),xytext=(-9,0),textcoords="offset points",
                       arrowprops={"arrowstyle":"->","color":"#303030","lw":.75})
    a.set(yticks=range(len(subjects)),yticklabels=subjects,xlabel=xlabel)
    a.invert_yaxis()
    _shape_legend(a,palette,loc="center left",bbox_to_anchor=(1,.5))
    return fig


@mpl.rc_context(STYLE)
def geographic_surface(data):
    """Three-dimensional layers from supplied numeric coordinates and values."""
    _long(data,["x","y","value"])
    fig=plt.figure(figsize=(6.8,5.5),layout="constrained")
    a=fig.add_subplot(projection="3d")
    layers=data.groupby("layer",sort=False) if "layer" in data else [("Surface",data)]
    for i,(name,z) in enumerate(layers):
        if len(z)<3:
            raise ValueError("Each surface must have at least three distinct coordinate rows.")
        artist=a.plot_trisurf(z.x,z.y,z.value,cmap=("Blues","Oranges","Greens")[i%3],
                             alpha=.78,linewidth=.16,antialiased=True)
        fig.colorbar(artist,ax=a,shrink=.42,pad=.08,label=str(name))
    a.set(xlabel="X",ylabel="Y",zlabel="Value")
    return fig
