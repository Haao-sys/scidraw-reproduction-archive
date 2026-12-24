"""Reference volcano layouts, enrichment combinations and numeric tables."""
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from 对照基础 import INK, axis, grouped, hue, order, palette


def volcano(fig,profile,data,extras):
    code=profile["case"]
    colors=palette(profile,2,{"049":["#85A7D2","#B9C985"],"050":["#577EA9","#9F7AB5"],"051":["#A97B98","#81147D"],
                               "056":["#624D73","#A44B69"],"057":["#7EA640","#E6B82F"]}.get(code))
    table=data.dropna(subset=["effect","q"]).copy()
    if table.empty:
        raise ValueError("Supply at least one complete volcano row.")
    table=table.loc[table.q.between(0,1,inclusive="right")].copy()
    if table.empty:
        raise ValueError("Adjusted P values must be in (0, 1].")
    x=table.effect.to_numpy(float); y=-np.log10(table.q.to_numpy(float))
    ax=fig.add_axes({"049":(.13,.27,.78,.62),"050":(.10,.22,.70,.66),
                    "051":(.16,.166,.75,.72),"056":(.094,.216,.30,.58),
                    "057":(.091,.196,.36,.65)}[code])
    cut={"049":.65,"050":.46,"051":1.,"056":.51,"057":.33}[code]
    threshold=1.301
    if code=="050":
        threshold_vector=1.22/(np.abs(x)+.10)
        right=max(1.05,np.quantile(abs(x),.996)*1.05)
        curve=np.linspace(.03,right,400)
        ax.plot(curve,1.22/(curve+.10),color="#62636B",lw=.77,ls=":")
        ax.plot(-curve,1.22/(curve+.10),color="#62636B",lw=.77,ls=":")
    else:
        threshold_vector=threshold
        ax.axvline(-cut,ls="--",lw=.78,c="#60656C")
        ax.axvline(cut,ls="--",lw=.78,c="#60656C")
        if code!="049":
            ax.axhline(threshold,color="#62666C",lw=.62,ls=":")
    mask=(np.abs(x)>=cut)&(y>threshold_vector)
    lim=max(1.0,np.nanquantile(np.abs(x),.999)*1.10)
    ymax=max(threshold+1,np.nanquantile(y,.998)*1.09)
    if code=="049":
        ax.axvspan(-lim,-cut,color=hue(colors[0],.29),ymin=.27,zorder=0)
        ax.axvspan(cut,lim,color=hue(colors[1],.36),ymin=.27,zorder=0)
    if code=="051":
        ax.scatter(x[~mask],y[~mask],s=18,facecolor="#FAF9F9",edgecolor="#717175",lw=.54,
                   alpha=.64,rasterized=True,zorder=3)
    else:
        ax.scatter(x[~mask],y[~mask],s=7.2,c="#73757A" if code=="050" else "#A2A4A7",
                   lw=0,alpha=.46,rasterized=True)
    for j,region in enumerate([x<0,x>=0]):
        valid=mask&region
        d=table.loc[valid]
        ax.scatter(x[valid],y[valid],c=colors[j],s=26 if code=="051" else 11 if code=="056" else 13,
                   alpha=.83,lw=.41 if code=="051" else 0,
                   edgecolor="#727277" if code=="051" else "none",rasterized=True,zorder=4)
        if "label" in d:
            marked=d.loc[d.label.fillna("").astype(str).ne("")].nlargest(3,"effect") if j else d.loc[d.label.fillna("").astype(str).ne("")].nsmallest(3,"effect")
            for k,row in enumerate(marked.itertuples()):
                outline={"fc":"white","ec":"#7B7C80","lw":.43,"boxstyle":"round,pad=.12"} if code=="051" else None
                ax.annotate(str(row.label),(row.effect,-np.log10(row.q)),xytext=(2,3+k%2*3),
                            textcoords="offset points",fontsize=7.8 if code=="051" else 6.7,color=INK,
                            bbox=outline,clip_on=True,zorder=5)
    ax.set(xlim=(-lim,lim),ylim=(0,ymax),xlabel="$\\log_{2}$ fold change",ylabel="−$\\log_{10}$ adjusted P")
    axis(ax,full=code in {"049","050","056","057"},small=code in {"049","056","057"})
    if code=="050":
        fig.legend(handles=[Line2D([],[],marker="o",ms=4.2,lw=0,c=c,label=l) for c,l in
                            zip(["#8B8D92",*colors],["Background","Lower","Higher"])],
                   loc="center left",bbox_to_anchor=(.80,.59),frameon=False,fontsize=7.5)
    if code=="049" and "ranks" in extras:
        hits=extras["ranks"]
        if "hit" in hits:
            ranks=hits.loc[hits.hit.astype(str).str.casefold().isin({"true","1","yes"}),"rank"].to_numpy(float)
        else:
            ranks=hits["rank"].to_numpy(float)
        rows=fig.add_axes((.13,.147,.78,.10))
        lo,hi=hits["rank"].min(),hits["rank"].max()
        m=(hi+lo)*.5
        for j,c in enumerate(colors):
            partial=ranks[ranks<=m] if j==0 else ranks[ranks>=m]
            rows.vlines(partial,j+.10,j+.76,color=c,lw=.65)
        rows.set(xlim=(lo,hi),ylim=(0,2),xticks=[],yticks=[.42,1.42],yticklabels=["Low","High"])
        rows.tick_params(axis="y",length=0,labelsize=6)
        axis(rows,full=True,small=True)
    if code in {"056","057"}:
        terms=extras["terms"]
        directions=grouped(terms,"direction")
        if code=="056":
            for j,(label,sub) in enumerate(directions[:2]):
                sub=sub.nsmallest(8,"q")
                right=fig.add_axes((.45+j*.255,.215,.226,.61))
                y=np.arange(len(sub))[::-1]
                z=-np.log10(sub.q.clip(lower=1e-300,upper=1))
                right.barh(y,z,height=.64,color=colors[j],alpha=.78)
                for i,(yy,name) in enumerate(zip(y,sub.term)):
                    text=str(name)
                    right.text(.015*max(z),yy,text if len(text)<26 else text[:24]+"…",va="center",
                               ha="left",fontsize=6.0,color="white",clip_on=True)
                right.set(yticks=[],xlabel="−$\\log_{10}$ adjusted P",title=str(label).title())
                right.title.set_fontsize(8.3)
                axis(right,small=True)
        else:
            right=fig.add_axes((.629,.22,.316,.61))
            sub=pd.concat([z.nsmallest(7,"q") for _,z in directions])
            y=np.arange(len(sub))[::-1]
            z=-np.log10(sub.q.clip(lower=1e-300,upper=1))
            colored=np.repeat(colors[:len(directions)], [min(7,len(a)) for _,a in directions])
            right.barh(y,z,color=colored,height=.73,ec="#6A6A61",lw=.42)
            labs=[str(t)[:29] for t in sub.term]
            right.set(yticks=y,yticklabels=labs,xlabel="−$\\log_{10}$ adjusted P")
            axis(right,small=True)
            right.tick_params(axis="y",labelsize=6.35,pad=1.5,length=0)


def forest(fig,profile,data):
    code=profile["case"]
    rows=order(data.label)
    n=len(rows)
    center=fig.add_axes((.424,.155,.313,.727))
    labels=fig.add_axes((.048,.155,.350,.727),sharey=center)
    numbers=fig.add_axes((.758,.155,.199,.727),sharey=center)
    y=np.arange(n)[::-1]
    lookup=dict(zip(rows,y))
    finite=np.isfinite(data[["estimate","minimum","maximum"]]).all(axis=1)
    if not finite.any():
        raise ValueError("At least one comparison needs a finite estimate and interval.")
    rec=data.loc[finite]
    ratio=code!="087" and (rec.minimum>0).all()
    ref=1. if ratio else 0.
    xmin=min(rec.minimum.min(),ref)
    xmax=max(rec.maximum.max(),ref)
    pad=max(.002,(xmax-xmin)*.065)
    if ratio:
        xmin=max(xmin-pad,.01)
    else:
        xmin-=pad
    xmax+=pad
    if code=="087":
        center.axvspan(xmin,ref,fc="#DCE8F4",alpha=.73)
        center.axvspan(ref,xmax,fc="#F1D8D6",alpha=.73)
    for j,(name,sub) in enumerate(grouped(rec,"group") if code=="088" else [("",rec)]):
        off=.12*(-1)**j if code=="088" else 0
        yy=sub.label.map(lookup).to_numpy()+off
        c=np.where(sub.estimate>=ref,"#B45F61","#4F779A") if code=="087" else palette(profile,2,["#21252A","#B87C81"])[j%2]
        center.hlines(yy,sub.minimum,sub.maximum,color=c,lw=.81,zorder=3)
        center.scatter(sub.estimate,yy,c=c,marker="s" if code=="089" else "o" if j else "D",s=18,linewidths=0,zorder=4)
    center.axvline(ref,ls="--",color="#7D8187",lw=.78,zorder=1)
    center.set(xlim=(xmin,xmax),ylim=(-.5,n-.46),yticks=[],xlabel="Hazard ratio" if ratio else "Effect estimate")
    axis(center)
    if code=="088" and ratio and xmax/xmin>3.:
        center.set_xscale("log")
    for k,feat in enumerate(rows):
        row=data.loc[data.label.eq(feat)].iloc[0]
        yf=y[k]
        if k%2 and code!="088":
            for ax in [center,labels,numbers]:
                ax.axhspan(yf-.50,yf+.50,color="#F0F1F3",zorder=-6)
        labels.text(.01,yf,str(feat),fontsize=7.7,va="center")
        if "n" in row:
            labels.text(.97,yf,str(row.n),fontsize=7.4,ha="right",va="center")
        numbers.text(.0,yf,f"{row.estimate:.2f} [{row.minimum:.2f}, {row.maximum:.2f}]" if finite.loc[row.name] else "—",
                     fontsize=7.1,va="center")
        if "stat" in row:
            numbers.text(.999,yf,str(row.stat),ha="right",va="center",fontsize=6.5)
    labels.text(0,1.018,"Variable",transform=labels.transAxes,fontsize=8.5,fontweight="bold")
    labels.text(.98,1.018,"Count",transform=labels.transAxes,ha="right",fontsize=8.5,fontweight="bold")
    numbers.text(0,1.018,"Estimate [95% CI]",transform=numbers.transAxes,fontsize=8.0,fontweight="bold")
    numbers.text(1,1.018,"P",transform=numbers.transAxes,ha="right",fontsize=8.0,fontweight="bold")
    for a in [labels,numbers]:
        a.set(xlim=(0,1),yticks=[])
        a.set_axis_off()
