"""Reference variants for distributions, time courses and density ridges."""
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from 对照基础 import INK, axis, color_map, density_1d, grouped, hue, in_frame, order, palette, tag


def shade(ax,color):
    xmin,xmax=ax.get_xlim()
    ymin,ymax=ax.get_ylim()
    ax.imshow(np.linspace(.25,0,128)[:,None],extent=[xmin,xmax,ymin,ymax],aspect="auto",
              origin="lower",cmap=color_map(["white",color]),vmin=0,vmax=1,zorder=-2)
    ax.set(xlim=(xmin,xmax),ylim=(ymin,ymax))


def distribution(fig,profile,data):
    code=profile["case"]
    data=data.loc[np.isfinite(data.value)].copy()
    if data.empty:
        raise ValueError("Distribution plots need finite values.")
    if code in {"010","011"}:
        vertical_rain(fig,profile,data)
        return
    if code=="111" and "facet" in data and data.facet.nunique()>1 and abs(data.value.max())>6*max(.01,abs(data.value.median())):
        broken_bars(fig,profile,data)
        return
    if code in {"008","009","066","067"}:
        distribution_horizontal(fig,profile,data)
        return
    if code=="112" and "facet" in data:
        grouped_dose(fig,profile,data)
        return
    panels=grouped(data,"facet") if code in {"010","111","129","130","131","132","133","139"} else [("",data)]
    if code=="133" and len(panels)==1 and data.group.nunique()>=5:
        names=order(data.group)
        panels=[("",data.loc[data.group.eq(name)]) for name in names]
    names=order(data.group)
    colors=palette(profile,len(names))
    if code in {"109","110"}:
        colors=palette(profile,len(names),["#777779","#B28A39","#B28A39","#69A355","#69A355"])
    if code in {"132","133"}:
        colors=palette(profile,max(2,len(names)),["#E9A8C4","#234E9F"] if code=="132" else ["#A7A6AB","#EB94AA"])
    color=dict(zip(names,colors))
    area=(.078,.19,.96,.83) if code in {"129","130","131","132","133","139"} else (.15,.19,.93,.89)
    axes=in_frame(fig,len(panels),columns=min(10,len(panels)) if code in {"132","133","139"} else len(panels),area=area,gap=(.031,.12))
    rng=np.random.default_rng(193+int(code))
    bars=code in {"108","109","110","111"}
    violins=code in {"129","131","132","133","134","010"}
    ymin,ymax=data.value.min(),data.value.max()
    neutral="#4B4F52"
    for i,((label,table),ax) in enumerate(zip(panels,axes)):
        groups=grouped(table,"group")
        clipped=code=="111" and len(panels)>1 and i==1 and table.value.max()>10*ymax/max(table.value.max(),.01)
        for j,(group,part) in enumerate(groups):
            values=part.value.to_numpy()
            c=color[group]
            if bars:
                fill="white" if code=="108" or code=="109" and j in {1,3} else hue(c,.50)
                hatch="++" if code=="109" and j not in {1,3} else None
                ax.bar(j,values.mean(),width=.56,color=fill,edgecolor=c if code=="108" else neutral,
                       linewidth=1.03,hatch=hatch,zorder=2)
                ax.errorbar(j,values.mean(),yerr=values.std(ddof=1) if len(values)>1 else 0,
                            color=neutral,fmt="none",capsize=3,lw=.86,zorder=3)
            if violins:
                pos,width=density_1d(values)
                if len(pos):
                    if code=="010":
                        ax.fill_betweenx(pos,j-.49*width,j,facecolor=hue(c,.36),edgecolor=c,lw=.76)
                    else:
                        ax.fill_betweenx(pos,j-.36*width,j+.36*width,facecolor=hue(c,.42),
                                         edgecolor=c if code!="134" else neutral,lw=.77,zorder=1)
            if not bars:
                bp=ax.boxplot(values,positions=[j+.11 if code=="010" else j],widths=.13 if violins else .38,
                    patch_artist=True,showfliers=False,zorder=3,
                    medianprops={"color":c if violins else neutral,"lw":1.12},
                    whiskerprops={"color":neutral,"lw":.76},capprops={"color":neutral,"lw":.76})
                bp["boxes"][0].set(fc=hue(c,.54) if not violins else hue("white",.75),ec=c,lw=.83)
            if code not in {"132","133","134","129","130"} or bars:
                jit=rng.uniform(-.16,.16,len(values))
                if code=="010":
                    jit=jit*.62+.18
                ax.scatter(j+jit,values,s=13 if bars else 9,c=c,alpha=.63,lw=0,zorder=4)
        if code in {"138","139"} and "pair" in table:
            lookup={grp:j for j,(grp,_) in enumerate(groups)}
            for _,part in table.groupby("pair",sort=False):
                if part.group.nunique()>1:
                    xx=part.group.map(lookup).to_numpy()
                    jj=np.argsort(xx)
                    ax.plot(xx[jj],part.value.to_numpy()[jj],c="#9A9D9F",ls=":",lw=.79,zorder=1)
        axis(ax,full=code in {"010","129","130","131","139"},small=len(panels)>4)
        short=code in {"132","133"}
        ax.set(xticks=np.arange(len(groups)),xticklabels=[] if short else [str(k) for k,_ in groups],
               xlim=(-.63,len(groups)-.38))
        if not short:
            ax.tick_params(axis="x",labelrotation=42 if len(groups)>3 or code in {"129","130","131"} else 0)
        if code not in {"129","130","111"} and not bars and ymax>ymin:
            ax.set_ylim(ymin-.10*(ymax-ymin),ymax+.18*(ymax-ymin))
        if code=="111" and clipped:
            ax.spines["bottom"].set_linestyle("--")
        if code in {"129","130","131","132","139"} and label:
            if code in {"129","130"}:
                tones=["#48A7B8","#8B6AAF","#CC7668","#6F9D75"]
                shade(ax,tones[i%len(tones)])
                tag(ax,label,tones[i%len(tones)],size=8.0)
            else:
                tag(ax,label,palette(profile,len(panels))[i] if code=="132" else "#E4D7CD")
        elif len(panels)>1 and label:
            ax.set_title(str(label),fontsize=9.0,pad=3)
        if i==0:
            ax.set_ylabel({"108":"Mean length (cm)","109":"Relative expression","110":"Relative expression",
                           "111":"Relative expression","131":"PGS Z-score","132":"A/T content",
                           "135":"Neutralization titre","138":"Mean mutation diversity"}.get(code,"Measurement"))
    if code in {"109","110","111","132"}:
        handles=[Patch(color=color[k],label=str(k)) for k in names[:6]]
        fig.legend(handles=handles,loc="upper right",bbox_to_anchor=(.97,.99),frameon=False,
                   fontsize=7.7,handlelength=.9,columnspacing=.8,ncol=min(3,len(handles)))


def grouped_dose(fig,profile,data):
    ax=fig.add_axes((.105,.18,.865,.68))
    facets=order(data.facet)
    names=order(data.group)
    colors=palette(profile,len(names),["#E3E3E3","#F0F1F3","#718EB3","#C87C48"])
    size=.82/max(1,len(names))
    for i,g in enumerate(names):
        by=data.loc[data.group.eq(g)].groupby("facet",sort=False).value.agg(["mean","std"]).reindex(facets)
        x=np.arange(len(facets))+(i-(len(names)-1)/2)*size
        ax.bar(x,by["mean"],yerr=by["std"].fillna(0),width=size*.87,color=colors[i],
               ec="#45484A",lw=.73,capsize=2,label=g,error_kw={"lw":.55})
    ax.set(xticks=np.arange(len(facets)),xticklabels=facets,xlabel="Variant",ylabel="Response")
    axis(ax,full=True)
    ax.legend(loc="lower left",bbox_to_anchor=(0,1.02),ncol=len(names),fontsize=7.7,frameon=False)


def distribution_horizontal(fig,profile,data):
    code=profile["case"]
    panels=grouped(data,"facet") if code=="066" else [("",data)]
    cols=2 if code=="066" else 1
    axes=in_frame(fig,len(panels),columns=cols,area=(.23,.13,.96,.91),gap=(.055,.11))
    names=order(data.group)
    colors=palette(profile,len(names))
    rng=np.random.default_rng(1069+int(code))
    for i,((label,table),ax) in enumerate(zip(panels,axes)):
        groups=grouped(table,"group")
        for j,(group,part) in enumerate(groups):
            values=part.value.to_numpy()
            color=colors[names.index(group)]
            offset=len(groups)-j-1
            d,width=density_1d(values)
            if code in {"066","067"}:
                color={"066":["#BB4C4D","#4968A2","#A45E87","#6086AF"],
                       "067":["#AA433F","#65569C"]}[code][i%4 if code=="066" else bool(np.median(values)>=0)]
                ax.scatter(values,offset+rng.uniform(-.15,.15,len(values)),c=color,
                           s=5.,alpha=.57,lw=0,rasterized=True)
                left,right=np.quantile(values,[.2,.8])
                ax.plot([left,right],[offset,offset],lw=1.9,c=color)
            else:
                density_direction=-1 if code=="009" and j%2 else 1
                if len(d):
                    ax.fill_between(d,offset,offset+.62*width*density_direction,
                                    color=hue(color,.55),edgecolor=color,lw=.76)
                ax.boxplot(values,positions=[offset-.09],orientation="horizontal",
                           widths=.15,showfliers=False,patch_artist=True,zorder=4,
                           boxprops={"facecolor":"#FFFFFF","edgecolor":INK,"lw":.70},
                           medianprops={"color":INK,"lw":.8})
                ax.scatter(values,offset-.17+rng.uniform(-.07,.02,len(values)),
                           s=4,c=color,alpha=.35,lw=0,rasterized=True)
                if code=="009":
                    qq=np.quantile(values,np.linspace(.1,.9,9))
                    ax.scatter(qq,[offset+.075*density_direction]*len(qq),c="#242424",s=8,zorder=4,lw=0)
        axis(ax,small=len(groups)>9)
        ax.set(yticks=np.arange(len(groups)),yticklabels=[str(g) for g,_ in groups][::-1],
               xlabel={"008":"Time (kyr BP)","009":"Distance (pixels)","011":"Overlap (%)"}.get(code,"$\\log_{2}$ fold change"))
        ax.tick_params(axis="y",labelsize=6.8 if len(groups)>17 else 8.3)
        if code=="008":
            ax.invert_xaxis()
            ax.set_ylim(-.35,len(groups)-.17)
        if code in {"066","067"}:
            ax.axvline(0,ls=(0,(2,3)),lw=.75,c="#535860",zorder=0)
        if code=="066":
            tag(ax,label,"#E1E2E7")


def trend(fig,profile,data):
    code=profile["case"]
    panels=grouped(data,"facet") if code in {"042","094","095"} else [("",data)]
    n=len(panels)
    area=(.095,.185,.96,.864) if n>1 else (.145,.154,.925,.875)
    cols=2 if code=="042" else min(4,n)
    if code=="159":
        area=(.105,.165,.67,.88)
    names=order(data.group) if "group" in data else [""]
    special={"093":["#BA956E","#72429B"],"094":["#8C51B0","#3D80AE","#5D9D67","#D87C84"],
             "095":["#918F90","#ED8059"],"096":["#161616","#E3AC1C"],"153":["#3278AF","#E88C36"],
             "154":["#3D4B91","#3A9262","#CD4D50"],"155":["#2581C6","#F56A16"],
             "156":["#34578B","#9C9C9C"],"159":["#0F1315","#D33439"]}
    colors=palette(profile,len(names),special.get(code))
    axes=in_frame(fig,n,columns=cols,area=area,gap=(.078,.14))
    for i,((heading,frame),ax) in enumerate(zip(panels,axes)):
        groups=grouped(frame,"group")
        for j,(label,table) in enumerate(groups):
            c=colors[names.index(label)] if label in names else colors[0]
            if code in {"042","094"}:
                c=palette(profile,4,["#638F68","#C49836","#AC83A2","#CF8777"] if code=="042" else special[code])[i%4]
            if code=="157":
                from matplotlib import colormaps
                c=colormaps["turbo"](j/max(len(groups)-1,1))
            table=table.sort_values("x")
            x=table.x.to_numpy()
            y=table.y.to_numpy()
            if "lower" in table and "upper" in table:
                lower,upper=table.lower.to_numpy(),table.upper.to_numpy()
                if code in {"042","093","094","095","156"}:
                    ax.fill_between(x,lower,upper,color=hue(c,.22),lw=0)
                if code in {"096","159"}:
                    ax.errorbar(x,y,np.maximum(0,np.vstack([y-lower,upper-y])),fmt="none",
                                c=c,lw=.73,capsize=2.)
            marker=("o" if code in {"096","154","159"} else ("s" if j==0 else "o") if code=="153" else None)
            ax.plot(x,y,c=c,lw=.83 if code=="157" else 1.45,marker=marker,
                    markersize=4.9 if code=="096" else 4.1,
                    mfc=c if code=="096" else "white",label=label)
            if code in {"155","156"}:
                ax.scatter(x,y,c=[c],s=7,alpha=.46,lw=0)
        axis(ax,full=code in {"096","153","155","157"},small=n>2)
        if code in {"153","157"} and (frame.x>0).all():
            ax.set_xscale("log")
        if code=="093":
            xx=frame.x.to_numpy()
            for frac in [.40,.59]:
                ax.axvline(xx.min()+frac*(xx.max()-xx.min()),ls="--",lw=.71,color="#909395")
        if code=="096":
            x=frame.x.to_numpy()
            ax.axvspan(x.min(),x.min()+.125*np.ptp(x),color="#DAE0EF",zorder=0)
            ax.axvspan(x.max()-.16*np.ptp(x),x.max(),color="#DAE0EF",zorder=0)
            ax.text(.055,.94,"Basal",transform=ax.transAxes,fontsize=9,fontweight="bold")
            ax.text(.86,.94,"Clamp",transform=ax.transAxes,fontsize=9,fontweight="bold")
        if code=="042":
            d=frame.sort_values("x")
            mini=ax.inset_axes([.12,.60,.42,.34])
            q=d.iloc[:len(d)//2]
            mini.plot(q.x,q.y,color=c,lw=1)
            if "lower" in q and "upper" in q:
                mini.fill_between(q.x.to_numpy(),q.lower.to_numpy(),q.upper.to_numpy(),color=hue(c,.27))
            mini.tick_params(labelsize=4.8,length=1.9)
        if n>1 and heading:
            ax.set_title(str(heading),fontsize=9.0,pad=4)
        if i==0:
            ax.set_ylabel({"042":"HR (95% CI)","093":"ΔF/F (%)","094":"Fluorescence ratio","095":"ΔF/F",
                           "096":"GIR","153":"Shift (nm)","154":"Ionic conductivity","155":"Intensity",
                           "156":"Coordination","157":"Loss modulus","159":"Body weight (g)"}.get(code,"Response"))
        ax.set_xlabel({"042":str(heading),"153":"Concentration (M)","154":"Concentration (M)","155":"Wavelength (nm)",
                       "156":"Triplets (ordered)","157":"Frequency (Hz)","159":"Weeks"}.get(code,"Time (s)"))
        if n==1 and len(groups)<=5:
            ax.legend(frameon=False,fontsize=8.7,loc="best",handlelength=1.4)
        if code=="156":
            side=ax.inset_axes([1.02,0,.16,1])
            for j,(_,table) in enumerate(groups):
                a,b=density_1d(table.y.to_numpy(),ax.get_ylim())
                if len(a):
                    side.fill_betweenx(a,0,b,color=hue(colors[j],.41))
            side.set_ylim(ax.get_ylim())
            side.set_axis_off()
    if code=="159":
        ax=fig.add_axes((.752,.165,.198,.715))
        vals=[piece.sort_values("x").y.iloc[-1] for _,piece in grouped(data,"group")]
        for j,v in enumerate(vals):
            xx=np.arange(2)+(j-(len(vals)-1)/2)*.25
            heights=[v*.21,v*.72]
            ax.bar(xx,heights,width=.22,ec=colors[j],fc="white",lw=1.1)
        ax.set(xticks=[0,1],xticklabels=["Fat","Lean"],ylabel="Composition")
        axis(ax)
    if code=="157":
        ax=axes[0]
        handles,labels=ax.get_legend_handles_labels()
        ax.legend(handles[::3],labels[::3],loc="center left",bbox_to_anchor=(1, .50),frameon=False,
                  fontsize=6.6,ncol=2,handlelength=1.0,columnspacing=.45)
        p=ax.get_position()
        ax.set_position([p.x0,p.y0,p.width*.81,p.height])


def ridge(fig,profile,data,extras):
    code=profile["case"]
    groups=order(data.group)
    panels=grouped(data,"facet")
    cols={"161":1,"162":6,"163":4,"164":1,"165":2}.get(code,2)
    area=(.16,.14,.76,.92) if code=="164" else (.14,.145,.95,.91)
    n=len(panels)
    axes=in_frame(fig,n,columns=cols,area=area,gap=(.037,.12))
    base=palette(profile,len(groups))
    for i,((label,part),ax) in enumerate(zip(panels,axes)):
        vals=part.value.to_numpy()
        low,high=np.quantile(vals,[.002,.998])
        if high<=low:
            high=low+.01
        for j,(name,frame) in enumerate(grouped(part,"group")):
            offset=len(groups)-j-1
            h,w=density_1d(frame.value.to_numpy(),(low,high))
            c=base[j%len(base)]
            if code=="161":
                c=color_map(["#B4D3C8","#164A58"] if i!=1 else ["#E4CCD8","#723E77"])(j/max(len(groups)-1,1))
            if code=="165":
                c=color_map(["#D98349","#F2D472","#70BF80","#448CB5"])(j/max(len(groups)-1,1))
            ax.axhline(offset,lw=.55,color="#C5CAD0",zorder=0)
            if len(h):
                ax.fill_between(h,offset,offset+w*.96,color=hue(c,.64),edgecolor=c,lw=.58,zorder=2)
            if code in {"161","165"}:
                ax.axvline(frame.value.median(),ymin=(offset+.07)/(len(groups)+.10),
                           ymax=(offset+.5)/(len(groups)+.10),color="#555963",lw=.53)
        ax.set(ylim=(-.15,len(groups)+.03),yticks=np.arange(len(groups)),yticklabels=groups[::-1] if i%cols==0 else (),
               xlabel={"161":["Core RMSD (Å)","A-loop RMSD (Å)","Distance (Å)"][i%3],
                       "164":"β (MAG)"}.get(code,"Value"))
        if len(panels)>1 and code!="161":
            tag(ax,label, "#E3E6EB")
        axis(ax,full=code in {"162","163","165"},small=code!="161")
        ax.tick_params(axis="y",length=0)
    if code=="164" and "effects" in extras:
        ax=fig.add_axes((.791,.14,.15,.78))
        effects=extras["effects"].set_index("label")["value"].reindex(groups).fillna(0).to_numpy()
        j=np.arange(len(groups))[::-1]
        ax.barh(j,effects,height=.72,color=np.where(effects<0,"#3E7FA7","#6BB39E"),ec="#4F6B70",lw=.52)
        ax.axvline(0,color="#666A71",lw=.75)
        ax.set(ylim=(-.15,len(groups)+.03),yticks=[],xlabel="Features")
        axis(ax)



def vertical_rain(fig,profile,data):
    code=profile["case"]
    panels=grouped(data,"facet") if code=="010" else [("",data)]
    groups=order(data.group)
    colors=palette(profile,len(groups),["#9490BE","#D89386"] if code=="010" else ["#936BF1","#EAC530"])
    ax=fig.add_axes((.14,.20,.766,.67) if code=="010" else (.21,.15,.70,.76))
    rng=np.random.default_rng(460)
    if code=="010":
        for i,(name,facet) in enumerate(panels):
            origin=i*(len(groups)+.93)
            for j,(group,part) in enumerate(grouped(facet,"group")):
                c=colors[groups.index(group)]
                xx=origin+.20+j*.42
                v=part.value.to_numpy(float)
                y,d=density_1d(v)
                if len(y):
                    ax.fill_betweenx(y,origin-.55*d,origin,fc=hue(c,.47),ec=c,lw=.62)
                box=ax.boxplot(v,positions=[xx],widths=.18,patch_artist=True,showfliers=False,zorder=3)
                box["boxes"][0].set(fc=hue(c,.65),ec=c,lw=.8)
                ax.scatter(xx+rng.uniform(.11,.23,len(v)),v,lw=0,c=c,s=9,alpha=.46,zorder=4)
        ax.set(xticks=[i*(len(groups)+.93)+.26 for i in range(len(panels))],
               xticklabels=[str(k) for k,_ in panels],ylabel="Measurement")
        simple=[Patch(fc=hue(c,.47),ec=c,label=n) for n,c in zip(groups,colors)]
        ax.legend(handles=simple,loc="upper left",fontsize=8.5,frameon=False,handlelength=.9)
        axis(ax,full=True)
    else:
        for i,(name,part) in enumerate(grouped(data,"group")):
            xx=i*.6
            v=part.value.to_numpy(float)
            y,d=density_1d(v)
            c=colors[i]
            if len(y):
                ax.fill_betweenx(y,xx+.04,xx+.04+d*.37,fc=hue(c,.73),ec=c,lw=.62)
            box=ax.boxplot(v,positions=[xx],widths=.11,patch_artist=True,showfliers=False,zorder=3)
            box["boxes"][0].set(fc=hue("white",.76),ec=c,lw=.8)
            for j,y in enumerate(v):
                center=xx-.15-rng.uniform(0,.09)
                ax.plot([center,center+.04+rng.uniform(0,.04)],[y,y],c=hue(c,.53),lw=.65,zorder=2)
        ax.set(xticks=np.arange(len(groups))*.6,xticklabels=groups,ylabel="Overlap (%)")
        axis(ax)


def broken_bars(fig,profile,data):
    facets=order(data.facet)
    groups=order(data.group)
    g=len(groups)
    colors=palette(profile,g,["#85888B","#D8945C","#657DA9"])
    low=fig.add_axes((.16,.18,.665,.396))
    high=fig.add_axes((.16,.601,.665,.237),sharex=low)
    pivot=data.groupby(["facet","group"],sort=False).value.agg(["mean","std"]).unstack().reindex(index=facets)
    width=.78/max(1,g)
    max_data=max(data.value.max(),1)
    mean_min=max(.04,data.value.quantile(.52))
    cutoff=mean_min*2.4
    upper_start=max(cutoff*1.14,max_data*.12)
    rng=np.random.default_rng(1171)
    for j,name in enumerate(groups):
        col=colors[j]
        x=np.arange(len(facets))+(j-(g-1)/2)*width
        mean=pivot["mean"][name].to_numpy()
        sem=pivot["std"][name].fillna(0).to_numpy()
        for ax in [low,high]:
            ax.bar(x,mean,width=width*.88,color=hue(col,.48),edgecolor=col,lw=.81)
            ax.errorbar(x,mean,yerr=sem,color=INK,fmt="none",capsize=2.4,lw=.7)
            for r,facet in enumerate(facets):
                subset=data.loc[data.group.eq(name)&data.facet.eq(facet),"value"]
                ax.scatter(x[r]+rng.uniform(-width*.22,width*.22,len(subset)),subset,s=9,c=col,alpha=.65,lw=.37,ec=INK)
            axis(ax)
    low.set(ylim=(0,cutoff),xticks=np.arange(len(facets)),xticklabels=facets,ylabel="Relative expression")
    high.set(ylim=(upper_start,max(max_data*1.12,upper_start*1.1)))
    high.tick_params(axis="x",bottom=False,labelbottom=False)
    high.spines["bottom"].set_visible(False)
    low.spines["top"].set_visible(False)
    for aa,y in [(low,1),(high,0)]:
        aa.plot([-.012,.012],[y-.018,y+.018],transform=aa.transAxes,color=INK,lw=.8,clip_on=False)
    fig.legend(handles=[Patch(fc=c,label=str(k)) for k,c in zip(groups,colors)],loc="upper center",bbox_to_anchor=(.53,.97),
               fontsize=8.4,ncol=min(3,g),frameon=False,handlelength=1.0)


def mirrored_violin(fig,profile,data):
    names=order(data.feature)
    groups=grouped(data,"group")
    if len(groups)!=2:
        raise ValueError("The mirrored source layout expects two measurement groups.")
    axes=[fig.add_axes((.081,.155,.36,.73)),fig.add_axes((.565,.155,.36,.73))]
    color=palette(profile,len(names))
    left=max(1.,abs(data.value.min()),abs(data.value.max()))*1.18
    offset={name:len(names)-j-1 for j,name in enumerate(names)}
    for i,((name,table),ax) in enumerate(zip(groups,axes)):
        for feature,part in grouped(table,"feature"):
            v=part.value.to_numpy(float)
            x,d=density_1d(v,(-left,left))
            pos=offset[feature]
            if len(x):
                c=color[names.index(feature)]
                ax.fill_between(x,pos-d*.39,pos+d*.39,color=hue(c,.55),edgecolor=c,lw=.62)
                lo,mid,hi=np.quantile(v,[.25,.5,.75])
                ax.plot([lo,hi],[pos,pos],c=INK,lw=.76)
                ax.scatter(mid,pos,s=9,c="white",ec=c,lw=.55,zorder=3)
            ax.axhline(pos,color="#D9DDE0",lw=.42,zorder=-1)
        ax.set(xlim=(left,-left) if i==0 else (-left,left),ylim=(-.55,len(names)-.43),yticks=[],xlabel=str(name))
        ax.xaxis.set_label_position("bottom")
        ax.tick_params(labeltop=True,top=True,labelbottom=False,bottom=False)
        axis(ax,small=True)
        ax.axvline(0,c="#AC7678",ls="--",lw=.55)
    for j,name in enumerate(names[::-1]):
        fig.text(.502,.155+.73*(j+.55)/(len(names)+.12),str(name),
                 ha="center",va="center",fontsize=8.3,color=color[len(names)-j-1])
