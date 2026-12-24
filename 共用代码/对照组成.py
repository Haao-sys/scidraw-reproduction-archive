"""Reference composition, circular tracks, and set overlap."""
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle
import numpy as np
import pandas as pd

from comparisons import upset
from 对照基础 import INK, axis, color_map, density_1d, grouped, hue, in_frame, order, palette, tag
from 对照矩阵 import colorbar


def bar(fig,profile,data,extras):
    code=profile["case"]
    if code in {"127","128"}:
        dual_bars(fig,profile,data)
        return
    groups=order(data.category)
    names=order(data["sample"])
    panels=grouped(data,"facet") if code in {"091","092","114"} else [("",data)]
    prior={"091":["#B34D53","#397C9C"],"092":["#759F5C","#246F5F","#A6BAD5","#7D4D91","#C396C4","#E8BD6D","#A7AAA8"],
           "113":["#5E8BB3","#EAAD70","#AA6B8E","#72B4C8","#A46F9A","#BF93BE","#AC52BD"],
           "114":["#118571","#95B84B","#117C49"],"116":["#A20D28","#D1C2AD","#F4E7DA"]}
    colors=palette(profile,len(groups),prior.get(code))
    if code in {"091","092"}:
        if len(panels)==1 and "group" in data:
            panels=grouped(data,"group")
        if len(panels)>1:
            mirror(fig,profile,panels,names,groups,colors)
            return
    if code=="116":
        stack_dots(fig,data,names,groups,colors)
        return
    if code in {"115","142"}:
        stack_with_side(fig,profile,data,extras,names,groups,colors)
        return
    axes=in_frame(fig,len(panels),columns=len(panels),area=(.12,.27,.95,.90),gap=(.089,.11))
    for i,((label,part),ax) in enumerate(zip(panels,axes)):
        samples=order(part["sample"])
        pivot=part.pivot_table(index="sample",columns="category",values="value",aggfunc="sum",fill_value=0).reindex(index=samples,columns=groups,fill_value=0)
        a=pivot.to_numpy(float)
        total=a.sum(axis=1)
        fit=np.divide(a,total[:,None],out=np.zeros_like(a),where=total[:,None]!=0)*100
        ys=np.zeros(len(samples))
        for j,c in enumerate(colors):
            ax.bar(np.arange(len(samples)),fit[:,j],bottom=ys,width=.81,color=c,
                   edgecolor=hue("#42474E",.52),lw=.31,label=groups[j])
            ys+=fit[:,j]
        if code=="113":
            for j in range(3,len(samples),3):
                ax.axvline(j-.5,c="#84838B",ls=(0,(2,2)),lw=.65)
                ax.text(j-1.5,102,f"{j//3*4} wk",ha="center",va="bottom",fontsize=7.7)
        elif len(panels)>1:
            ax.text(.5,-.39,str(label),transform=ax.transAxes,ha="center",fontsize=9,fontweight="bold")
        ax.set(xticks=np.arange(len(samples)),xticklabels=samples,ylim=(0,108))
        ax.tick_params(axis="x",labelrotation=58)
        if i==0:
            ax.set_ylabel("% of total")
        axis(ax,small=len(samples)>12)
    handles=[Patch(fc=c,label=str(g)) for g,c in zip(groups,colors)]
    fig.legend(handles=handles,loc="lower center",ncol=min(5,len(handles)),fontsize=7.2,
               frameon=False,bbox_to_anchor=(.54,.014),columnspacing=.72,handlelength=1.0)


def mirror(fig,profile,panels,names,groups,colors):
    pos=np.arange(len(names))[::-1]
    axes=[fig.add_axes((.095,.17,.342,.70)),fig.add_axes((.57,.17,.34,.70))]
    for i,((name,data),ax) in enumerate(zip(panels[:2],axes)):
        p=data.pivot_table(index="sample",columns="category",values="value",aggfunc="sum",fill_value=0).reindex(index=names,columns=groups,fill_value=0)
        a=p.to_numpy(float)
        if profile["case"]=="092":
            a=np.divide(a,a.sum(axis=1)[:,None],out=np.zeros_like(a),where=a.sum(axis=1)[:,None]!=0)
        elif np.max(a)<1.5:
            a=a*12
        left=np.zeros(len(names))
        for j,c in enumerate(colors):
            ax.barh(pos,a[:,j],left=left,height=.74,color=c,ec=hue("#444953",.58),lw=.45)
            left+=a[:,j]
        ax.set(yticks=[],ylim=(-.6,len(names)-.42),title=str(name))
        ax.title.set_fontsize(11)
        axis(ax,grid=True)
        if i==0:
            ax.invert_xaxis()
    for j,lab in enumerate(names[::-1]):
        fig.text(.502,.17+.70*(j+.60)/(len(names)+.18),str(lab),
                 fontsize=7.5 if len(names)>12 else 9,ha="center",va="center")
    fig.legend(handles=[Patch(fc=c,label=g) for c,g in zip(colors,groups)],frameon=False,
               fontsize=7.5,ncol=min(5,len(colors)),loc="lower center",bbox_to_anchor=(.5,.048))


def stack_dots(fig,data,names,groups,colors):
    ax=fig.add_axes((.115,.225,.835,.67))
    pivot=data.pivot_table(index="sample",columns="category",values="value",aggfunc="sum",fill_value=0).reindex(index=names,columns=groups,fill_value=0)
    a=pivot.to_numpy()
    if a.max()<1.5:
        a=a*23
    for j,row in enumerate(a):
        counter=0
        for k,v in enumerate(row):
            num=max(0,min(200,int(round(v))))
            ax.scatter([j]*num,np.arange(counter+1,counter+num+1),s=20,c=colors[k],ec=INK,lw=.53,zorder=2)
            counter+=num
    ax.set(xticks=np.arange(len(names)),xticklabels=names,ylabel="Observations")
    ax.tick_params(axis="x",rotation=90)
    axis(ax,small=True)
    inset=ax.inset_axes([.27,.52,.33,.48])
    totals=np.maximum(a.sum(axis=0),0)
    if totals.sum()>0:
        inset.pie(totals,colors=colors,wedgeprops={"edgecolor":INK,"linewidth":.55},autopct="%1.0f%%",
                  textprops={"fontsize":7.3})
    simple=[Line2D([],[],ls="none",marker="o",ms=5,mfc=c,mec=INK,label=g) for c,g in zip(colors,groups)]
    ax.legend(handles=simple,frameon=False,loc="upper left",fontsize=7.7)


def stack_with_side(fig,profile,data,extras,names,groups,colors):
    code=profile["case"]
    pivot=data.pivot_table(index="sample",columns="category",values="value",aggfunc="sum",fill_value=0).reindex(index=names,columns=groups,fill_value=0)
    a=pivot.to_numpy(float)
    data_sum=a.sum(axis=1)[:,None]
    a=np.divide(a,data_sum,out=np.zeros_like(a),where=data_sum!=0)
    left=fig.add_axes((.22,.19,.285,.73) if code=="115" else (.19,.15,.35,.78))
    pos=np.arange(len(names))[::-1]
    bound=np.zeros(len(names))
    for j,c in enumerate(colors):
        left.barh(pos,a[:,j],left=bound,height=.77,color=c,ec="white",lw=.35,label=groups[j])
        bound+=a[:,j]
    left.set(yticks=pos,yticklabels=names,ylim=(-.55,len(names)-.43),xlabel="Proportion")
    axis(left,full=code=="115",small=True)
    left.tick_params(axis="y",labelsize=6.7)
    if code=="115":
        mid=fig.add_axes((.55,.19,.20,.73),sharey=left)
        levels=np.array_split(np.arange(a.shape[1]),3)
        palettes=["#D1DBAF","#A4B477","#6E8B53"]
        base=np.zeros(len(names))
        for inds,c in zip(levels,palettes):
            part=a[:,inds].sum(axis=1)
            mid.barh(pos,part,left=base,height=.74,color=c,edgecolor="white",lw=.31)
            base+=part
        mid.set(xlabel="Proportion")
        mid.tick_params(labelleft=False,left=False)
        axis(mid,full=True,small=True)
        side=fig.add_axes((.79,.19,.123,.73),sharey=left)
        side.scatter(np.sum(a*np.linspace(0,1,a.shape[1]),axis=1)*100,pos,c=INK,s=10,lw=0)
        side.set_xlabel("Rate (%)",fontsize=8)
        side.tick_params(labelleft=False,left=False)
        axis(side,full=True,small=True,grid=True)
    else:
        side=fig.add_axes((.578,.15,.355,.78),sharey=left)
        values=a[:,0]*33
        other=a[:,-1]*42
        if "effects" in extras:
            e=extras["effects"].drop_duplicates("label").set_index("label")
            v=e.reindex(names)
            values=v.value.fillna(pd.Series(values,index=names)).to_numpy()
            if "other" in v:
                other=v.other.fillna(pd.Series(other,index=names)).to_numpy()
        for j,y in enumerate(pos):
            side.plot([values[j],other[j]],[y,y],lw=.90,color="#A4A6AA")
        side.scatter(values,pos,c=colors[0],s=18,lw=0)
        side.scatter(other,pos,fc="white",ec=colors[-1],s=18,lw=.78)
        side.set_xlabel("Count")
        side.tick_params(labelleft=False,left=False)
        axis(side,small=True,grid=True)
    fig.legend(handles=[Patch(fc=c,label=g) for c,g in zip(colors,groups)],ncol=min(4,len(groups)),
               fontsize=7.3,frameon=False,bbox_to_anchor=(.55,.025),loc="lower center")


def dual_bars(fig,profile,data):
    code=profile["case"]
    ax=fig.add_axes((.115,.265,.76,.62))
    r=ax.twinx()
    if code=="127":
        labels=data.term.astype(str)
        v=data.hits.to_numpy(float)
        right=-np.log10(data.q.clip(1e-300,1.0))
        yr="−$\\log_{10}$ adjusted P"
    else:
        labels=data.label.astype(str)
        v=data.value.to_numpy(float)
        right=data.other.to_numpy(float)
        yr="Second measurement"
    p=np.arange(len(labels))
    leftc,rightc=palette(profile,2,["#97A9D4","#82985E"] if code=="127" else ["#94B9D3","#D8B97B"])
    ax.bar(p,v,width=.65,color=hue(leftc,.56),ec=leftc,lw=.74)
    if code=="127":
        r.plot(p,right,color=rightc,lw=.83,marker="o",markersize=4.1)
    else:
        r.bar(p,right,width=.34,color=hue(rightc,.53),edgecolor=rightc,lw=.8)
        ax.axhline(np.median(v),c="#6090B7",ls="--",lw=.73)
    ax.set(xticks=p,xticklabels=labels,ylabel="Count" if code=="127" else "Measurement")
    ax.tick_params(axis="x",rotation=57)
    for t in ax.get_xticklabels():
        t.set_ha("right")
    r.set_ylabel(yr,color=rightc)
    axis(ax,full=True,small=True)
    r.tick_params(labelsize=8)
    handles=[Patch(fc=leftc,label="Count" if code=="127" else "Primary"),
             Line2D([],[],color=rightc,marker="o",label=yr)]
    ax.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,1.04),ncol=2,frameon=False,fontsize=8.2)


def set_figure(fig,profile,data):
    code=profile["case"]
    groups=order(data["set"])
    if code=="038":
        if len(groups)!=2:
            raise ValueError("The Venn layout needs two sets.")
        left,right=[set(data.loc[data["set"].eq(g),"item"]) for g in groups]
        venn(fig.add_axes((.20,.085,.62,.823)),left,right,groups,palette(profile,2,["#9B9C9E","#8759B9"]))
        return fig
    fig=upset(data,maximum_intersections=20 if code=="036" else 28,
              set_colors=dict(zip(groups,palette(profile,len(groups)))))
    fig.set_size_inches(10.,6.2 if code=="036" else 4.6)
    return fig


def venn(ax,left,right,groups,colors):
    for y,c in zip([.62,-.62],colors):
        ax.add_patch(Circle((0,y),.99,facecolor=hue(c,.80),edgecolor="#333438",lw=1.15))
    for y,t in zip([.80,0,-.80],[len(left-right),len(left&right),len(right-left)]):
        ax.text(0,y,str(t),color="#FFFFFF",fontsize=11,ha="center",va="center",fontweight="bold")
    ax.text(.43,1.62,str(groups[0]),ha="left",va="center",fontsize=9,color=colors[0])
    ax.text(-.38,-1.64,str(groups[1]),ha="right",va="center",fontsize=9,color=colors[1])
    ax.set(xlim=(-1.5,1.5),ylim=(-1.80,1.80),aspect="equal")
    ax.set_axis_off()


def rings(fig,profile,data,extras):
    code=profile["case"]
    if code in {"043","044"}:
        circular_heat(fig,profile,data,extras["sets"])
        return
    if "label" not in data:
        data=data.rename(columns={"sample":"label"})
    if "group" not in data and "category" in data:
        data=data.assign(group=data.category)
    if "group" not in data:
        data=data.assign(group="Series")
    names=order(data.label)
    groups=order(data.group)
    ax=fig.add_axes((.09,.087,.82,.822),projection="polar")
    petals=code in {"117","118"}
    half=code in {"136","137"}
    gap=code in {"136","137","140","141","160"}
    span=np.pi if half else 5.44 if gap else 2*np.pi
    offset=np.pi if half else np.pi*.36 if gap else np.pi/2
    ax.set_theta_offset(offset)
    ax.set_theta_direction(-1)
    step=span/max(1,len(names))
    theta=(np.arange(len(names))+.5)*step
    ax.set_thetalim(0,span)
    data=data.groupby(["label","group"],sort=False).agg({"value":"mean",**({"lower":"mean","upper":"mean"} if {"lower","upper"}.issubset(data.columns) else {})}).reset_index()
    value_max=max(1e-9,float(np.nanmax(np.abs(data.value))))
    inner=(.35 if petals else .63 if code in {"122","123","124","125"} else
           .43 if code in {"140","141","160"} else .26)*value_max
    colors=palette(profile,len(groups),["#6AA8C7","#AAC9DC","#D5E9F0"] if petals else None)
    spectrum=color_map(["#204A9E","#6FACCE","#F4E9D9","#EAA87B","#A42533"])
    bands=["#F0E7C5","#EEE7DE","#F3DEE6","#DBE9DE","#E5EBDC","#E3ECD9","#E7ECDE"]
    sectors=dict(zip(names,theta))
    if petals:
        for i,t in enumerate(theta):
            ax.bar(t,value_max*1.07,bottom=inner,width=step*.91,color=bands[i%len(bands)],ec="#777E7B",lw=.53,zorder=0)
            ax.bar(t,value_max*.052,bottom=inner+value_max*1.13,width=step*.91,
                   color=palette(profile,len(names))[i],ec="#777E7B",lw=.37)
    if code in {"136","137"}:
        for i,(name,sub) in enumerate(data.groupby("label",sort=False)):
            p=sectors[name]
            vals=float(sub.value.mean())
            err=max(.05*value_max,(sub.upper.mean()-sub.lower.mean())/2) if "upper" in sub else value_max*.12
            lm=inner+vals
            c=palette(profile,len(names))[i]
            if code=="136":
                ax.bar(p,err,bottom=lm-err/2,width=step*.30,color=hue(c,.50),ec=c,lw=.60)
                ax.plot([p,p],[lm-err,lm+err],c=c,lw=.9)
            else:
                radius=np.linspace(lm-err*1.4,lm+err*1.4,34)
                curve=step*.31*np.exp(-((radius-lm)/(err*.78))**2)
                ax.fill_betweenx(radius,p-curve,p+curve,fc=hue(c,.56),ec=c,lw=.60)
    elif code=="141":
        for group,c in zip(groups,colors):
            part=data.loc[data.group.eq(group)]
            t=part.label.map(sectors).to_numpy()
            v=part.value.to_numpy()
            ax.bar(t,abs(v),bottom=inner,width=step*.61,fc=hue(c,.37),ec=c,lw=.65)
            ax.scatter(t,inner+abs(v),s=10,c=c,zorder=3)
    elif code=="160":
        for j,(group,c) in enumerate(zip(groups,colors)):
            d=data.loc[data.group.eq(group)]
            v=d.value.to_numpy()
            t=d.label.map(sectors).to_numpy()
            ax.plot(t,inner+.25*value_max*j+abs(v)*.40,c=c,lw=.91,marker="o",ms=1.7)
            if len(t)>3:
                s=np.flatnonzero(np.diff(np.r_[0,t])>step*1.1)
                ax.scatter(t[s],inner+.25*value_max*j+abs(v[s])*.40,c=c,s=9,zorder=4)
    elif code=="140":
        for j,(group,c) in enumerate(zip(groups,colors)):
            d=data.loc[data.group.eq(group)]
            v=d.value.to_numpy()
            theta_sub=d.label.map(sectors).to_numpy()
            radial_base=inner+j*.22*value_max
            ax.bar(theta_sub,abs(v)*.20,bottom=radial_base,width=step*.89,color=c,ec="white",lw=.25)
    else:
        for j,(group,c) in enumerate(zip(groups,colors)):
            d=data.loc[data.group.eq(group)]
            vals=d.value.to_numpy()
            loc=d.label.map(sectors).to_numpy()
            if petals:
                width=step*.73/len(groups)
                xx=loc+width*(j-(len(groups)-1)/2)
                yy=abs(vals)
                start=inner
            elif code=="122":
                width=step*.82
                xx=loc
                yy=np.abs(vals)*(.73 if j%2 else .58)
                start=inner
            elif code in {"124","125"}:
                width=step*.88
                xx=loc
                yy=np.abs(vals)*(.57 if code=="124" else .76/len(groups))
                start=inner if code=="124" else inner+j*value_max*.11
            else:
                width=step*.86
                xx=loc
                yy=np.abs(vals)*(.67 if code=="123" else 1.)
                start=inner
            fill=[spectrum(norm) for norm in np.clip(abs(vals)/value_max,0,1)] if code in {"123","124"} else c
            if code=="125":
                fill=colormaps["Purples"](.47+j*.085)
            ax.bar(xx,yy,width=width,bottom=start,color=fill,edgecolor=c if petals else "white",lw=.51,zorder=2)
            if code=="118" and "upper" in d:
                dy=np.abs(d.upper.to_numpy()-vals)
                ax.errorbar(xx,start+yy,yerr=dy,color=INK,fmt="none",capsize=1.4,lw=.49,zorder=5)
    max_radius=inner+(1.37 if code in {"140","160","122"} else 1.30)*value_max
    ax.set_ylim(0,max_radius)
    stride=max(1,len(names)//69)
    ax.set_xticks(theta[::stride],labels=[str(k) for k in names[::stride]])
    ax.tick_params(axis="x",labelsize=7.4 if len(names)<20 else 5.6,pad=3.4)
    ax.set_yticklabels([])
    ax.grid(color="#DDE0E3",lw=.5 if code in {"136","137","141"} else .40)
    if code in {"117","118","122","123","124","125","140","160"}:
        ax.yaxis.grid(False)
        ax.xaxis.grid(False)
    ax.spines["polar"].set_color("#909496")
    if code=="141" and len(names)>3:
        close=np.r_[theta,theta[0]]
        for j in range(len(close)-1):
            start,end=close[j:j+2]
            if j==len(close)-2:
                continue
            line_t=np.linspace(start,end,32)
            line_r=inner*(.29+.71*abs(np.linspace(-1,1,32)))
            ax.plot(line_t,line_r,c="#738892",alpha=.54,lw=.64,zorder=1)
    if code in {"124","160"}:
        ax.text(.50,.46,"Group profiles",ha="center",va="center",transform=ax.transAxes,fontsize=8,color="#59616A")
    if half:
        inward=np.linspace(0,np.pi,150)
        ax.fill_between(inward,0,inner*.82,color="white",zorder=5)
        ax.plot(inward,np.full(150,inner*.82),color="#7C8187",lw=.65,zorder=6)
        for xt in ax.get_xticklabels():
            xx=xt.get_position()[0]
            xt.set_rotation(np.degrees(np.pi-xx)-90)
            xt.set_rotation_mode("anchor")
    if code=="125":
        inset=fig.add_axes((.394,.39,.21,.21))
        vals=[abs(data.loc[data.group.eq(g),"value"]).sum() for g in groups]
        if sum(vals)>0:
            inset.pie(vals,colors=colormaps["Purples"](np.linspace(.33,.76,len(groups))),
                      wedgeprops={"edgecolor":"white","linewidth":.6},autopct="%1.0f%%",textprops={"fontsize":6.3})
    if code in {"123","124"}:
        k=(.476,.39,.021,.21) if code=="123" else (.89,.74,.021,.16)
        colorbar(fig,ScalarMappable(norm=Normalize(0,value_max),cmap=spectrum),k,"Value")
    elif 1<len(groups)<=6 and code not in {"136","137"}:
        fig.legend(handles=[Patch(fc=c,label=g) for g,c in zip(groups,colors)],loc="upper right",bbox_to_anchor=(.96,.95),
                   fontsize=7.4,frameon=False,handlelength=1.0)


def circular_heat(fig,profile,data,sets_data):
    from 对照矩阵 import matrix
    block=matrix(data)
    ax=fig.add_axes((.10,.088,.79,.82),projection="polar")
    n,m=block.shape
    t=np.linspace(0,2*np.pi,n+1)
    rr=np.linspace(.55,1,m+1)
    ax.set_theta_offset(np.pi/2+.16)
    ax.set_theta_direction(-1)
    cmap=color_map(["#51895F","#F1EAE7","#CC6B9C"] if profile["case"]=="043" else ["#447FAA","#F4F0E6","#C15E4B"])
    pcm=ax.pcolormesh(t,rr,np.ma.masked_invalid(block.to_numpy().T),cmap=cmap,vmin=-1,vmax=1,shading="flat",edgecolors="white",linewidth=.26)
    for i in range(0,n,max(1,n//6)):
        ax.plot([t[i],t[i]],[.52,1.03],color="white",lw=3.8)
    at=(t[1:]+t[:-1])/2
    ax.set(ylim=(0,1.06),xticks=at[::max(1,n//58)],xticklabels=[str(x) for x in list(block.index)[::max(1,n//58)]],yticks=[])
    ax.tick_params(labelsize=6.4,pad=0)
    ax.spines["polar"].set_visible(False)
    colorbar(fig,pcm,(.894,.60,.015,.17),"Value")
    middle=fig.add_axes((.359,.366,.27,.268))
    names=order(sets_data["set"])
    sets=[set(sets_data.loc[sets_data["set"].eq(k),"item"]) for k in names]
    if profile["case"]=="043" and len(sets)>=2:
        venn(middle,sets[0],sets[1],["",""],["#B775A0","#8BAF78"])
    else:
        from collections import Counter
        items=set.union(*sets) if sets else set()
        signatures=Counter(tuple(i for i,s in enumerate(sets) if name in s) for name in items)
        choices=signatures.most_common(11)
        for j,(membership,count) in enumerate(choices):
            middle.bar(j,count,color="#6896B4",width=.64)
        middle.set(yticks=[],xticks=[])
        axis(middle,small=True)
        under=middle.inset_axes([0,-.57,1,.55],sharex=middle)
        under.set(xticks=[],yticks=[],ylim=(-.58,len(sets)-.42))
        for j,(membership,count) in enumerate(choices):
            if membership:
                under.plot([j,j],[min(membership),max(membership)],color="#4A5865",lw=.60)
                under.scatter([j]*len(membership),membership,color="#4A5865",s=4,lw=0)
        axis(under,small=True)
