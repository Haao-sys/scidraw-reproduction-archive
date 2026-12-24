"""Paired plots, ordination, fitted scatter, and reference density layouts."""
from matplotlib import colormaps
from matplotlib.patches import Ellipse, Rectangle
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.stats import pearsonr

from 对照基础 import INK, axis, color_map, density_1d, grouped, hue, in_frame, order, palette, shape_map, simple_legend, tag


def density_panel(ax,x,y,c="#327DA6",mode="filled",levels=7):
    values=np.asarray([x,y],dtype=float).T
    values=values[np.all(np.isfinite(values),axis=1)]
    if len(values)<3:
        return
    freq,xx,yy=np.histogram2d(*values.T,bins=55)
    z=gaussian_filter(freq,2.2).T
    maxval=z.max()
    if maxval<=0:
        return
    u=(xx[:-1]+xx[1:])/2
    v=(yy[:-1]+yy[1:])/2
    level=np.linspace(.13,1,levels)*maxval
    if mode=="line":
        ax.contour(u,v,z,levels=level[:-1],colors=[c],linewidths=.66)
    else:
        shade=color_map(["#F9FCFD",hue(c,.41),c])
        if mode=="rainbow":
            shade=color_map(["#F4FCFF","#67B6D4","#2C97A6","#E8C74F","#BD4E40"])
        ax.contourf(u,v,z,levels=level,cmap=shade,alpha=.91,antialiased=True)


def plot_pairs(fig,profile,data):
    code=profile["case"]
    data=data.select_dtypes(include=np.number).replace([np.inf,-np.inf],np.nan)
    ns=list(data.columns)
    if len(ns)<2:
        raise ValueError("A paired grid needs at least two numeric columns.")
    ns=ns[:12]
    n=len(ns)
    if code=="035":
        plot_linkage(fig,profile,data[ns].corr())
        return
    side=.81 if code in {"029","030"} else .91
    left=.093
    bottom=.095
    top=.92
    xspan=(side-left)/n
    yspan=(top-bottom)/n
    cm=(colormaps["OrRd"] if code in {"032","034"} else color_map(["#2C66AF","#74D1D9","#7BC77D","#F4C859","#E55A3D"]))
    cols=palette(profile,n)
    for i,xn in enumerate(ns):
        for j,yn in enumerate(ns):
            if code=="030" and j<i:
                continue
            rect=(left+i*xspan,bottom+(n-1-j)*yspan,xspan-.012,yspan-.014)
            ax=fig.add_axes(rect)
            both=data[[xn,yn]].copy() if i!=j else data[[xn]].copy()
            both=both.dropna()
            if i==j:
                if code in {"029","030"}:
                    x=both[xn].to_numpy()
                    ax.hist(x,bins=17,density=True,color=hue(cols[i],.65),edgecolor=cols[i],lw=.3)
                    gx,gy=density_1d(x)
                    if len(gx):
                        peaks=np.histogram(x,bins=17,density=True)[0].max()
                        ax.plot(gx,gy*peaks,color=cols[i],lw=.85)
                else:
                    ax.text(.5,.49,xn,transform=ax.transAxes,ha="center",va="center",
                            fontsize=8.5,fontweight="bold")
                    ax.set_axis_off()
                    continue
            elif j<i:
                corr=both.corr().iat[0,1]
                ax.set_facecolor(cm(np.clip((corr+1)*.49,.07,.99)) if code in {"031","032","033","034"} else hue("#D7867F" if corr>0 else "#689DBA",.20))
                label=f"{corr:.2f}"
                if code=="029" and len(both)>=3 and both.std().min()>0:
                    _,p=pearsonr(*both.to_numpy().T)
                    label=f"$R^2$ = {corr*corr:.2f}\nP = {p:.2g}"
                ax.text(.5,.5,label,transform=ax.transAxes,ha="center",va="center",fontsize=8.2 if n<8 else 6.9,
                        fontweight="semibold",color="#22262A")
                ax.set(xticks=[],yticks=[])
                axis(ax,full=True,small=True)
                continue
            elif len(both)>=3:
                x,y=both[xn].to_numpy(),both[yn].to_numpy()
                if code in {"031","032","033","034"}:
                    density_panel(ax,x,y,mode="rainbow")
                else:
                    ax.scatter(x,y,s=3.5,c=cols[i],alpha=.49,lw=0,rasterized=True)
                    if np.ptp(x)>0:
                        fit=np.polyfit(x,y,1)
                        xx=np.array([x.min(),x.max()])
                        ax.plot(xx,np.polyval(fit,xx),color="#B06C68",lw=.77)
            axis(ax,full=True,small=True)
            ax.xaxis.set_major_locator(MaxNLocator(3))
            ax.yaxis.set_major_locator(MaxNLocator(3))
            ax.tick_params(labelbottom=j==n-1,labelleft=i==0,length=2,pad=1.2,labelsize=5.7)
            if j==n-1 and code in {"029","030"}:
                ax.set_xlabel(xn,fontsize=8.5,labelpad=2)
            if i==0 and code in {"029","030"}:
                ax.set_ylabel(yn,fontsize=8.5,labelpad=2)
    if code in {"031","032","033","034"}:
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize
        cb=fig.colorbar(ScalarMappable(norm=Normalize(-1,1),cmap=cm),
                         cax=fig.add_axes((.933,.258,.018,.58)))
        cb.set_label("Correlation",fontsize=7.9)
        cb.ax.tick_params(labelsize=7)
    if code=="029":
        for j,nm in enumerate(ns):
            ax=fig.add_axes((.835,bottom+(n-1-j)*yspan,.142,yspan-.014))
            seq=data[nm].rolling(11,min_periods=1).mean()
            ax.scatter(np.arange(len(seq)),seq,s=4,c=cols[j],lw=0)
            axis(ax,small=True)
            ax.set(yticks=[],xticks=[] if j<n-1 else [0,len(seq)-1])
    if code=="030":
        ax=fig.add_axes((.47,.53,.49,.38))
        matrix=data[ns].corr().to_numpy()
        for i in range(n):
            for j in range(i+1,n):
                ax.plot([i,j],[i/(n-1),(j-1)/(n-1)],color="#BD6468" if matrix[i,j]>0 else "#547DA7",
                        lw=.28+abs(matrix[i,j])*2.0,alpha=.68,ls="-" if abs(matrix[i,j])>.37 else "--")
        ax.scatter(np.arange(n),np.arange(n)/(n-1),c="#59758D",s=13,zorder=4)
        ax.set_axis_off()


def plot_linkage(fig,profile,corr):
    n=len(corr)
    block=fig.add_axes((.28,.21,.55,.65))
    array=corr.to_numpy()
    for i in range(n):
        for j in range(i,n):
            size=.405*abs(array[i,j])
            block.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor="white",edgecolor="#D7DDE3",lw=.53))
            block.add_patch(Rectangle((j-size,i-size),2*size,2*size,facecolor=colormaps["RdBu"](np.clip(.5+.5*array[i,j],0,1)),lw=0))
    block.set(xlim=(-(n*.50),n-.5),ylim=(n-.44,-.43))
    block.set_xticks(range(n),list(corr.columns),rotation=90)
    block.set_yticks(range(n),list(corr.index))
    block.tick_params(labelsize=7,bottom=False,labelbottom=False,top=True,labeltop=True,right=True,labelright=True,left=False,labelleft=False,length=0)
    for j in range(min(4,n)):
        a,b=-(n*.38),j*(n-1)/max(1,min(4,n)-1)
        for i in range(j,n):
            weight=array[j,i]
            if abs(weight)>.12:
                block.plot([a,i],[b,i],color="#8CB5C6" if weight>=0 else "#D9CB6A",
                           lw=.48+abs(weight)*1.3,alpha=.75,zorder=5)
        block.scatter(a,b,s=12,color="#555889",zorder=7)
        block.text(a-.18,b,f"Group {j+1}",ha="right",va="center",fontsize=7.2)
    block.spines[:].set_visible(False)


def point_axes(ax,part,profile,code,*,show_fit=False,legend=False,ord=False):
    groups=grouped(part,"group")
    names=[name for name,_ in groups]
    overrides={
        "016":["#4789B2","#E4853B","#56575A"],"017":["#4C85A8","#9B6CA5","#4F5053"],
        "062":["#497FB4","#878686","#BE454D"],"063":["#3079AE","#A2A0A1","#BE362C"],
        "064":["#4477A6","#A7B6C9","#79A26F","#A9CE8B","#D49483","#B64948"],
        "065":["#6685A8","#5FAFCA","#7D74A8","#A786BB"],
        "068":["#72AAC7","#D9AD46","#B13E4B"],"069":["#72AAC7","#D9AD46","#B13E4B"],
        "145":["#3F6F9E","#7FB985","#658FC1","#65A572"],"152":["#DD2D68","#DD2D68"],
    }
    colors=palette(profile,len(groups),overrides.get(code))
    shapes=shape_map(names)
    for j,((name,data),color) in enumerate(zip(groups,colors)):
        x,y=data.x.to_numpy(),data.y.to_numpy()
        scatter_size=data["size"].clip(lower=4,upper=110).to_numpy()*.62 if "size" in data and code in {"147","151","150","149"} else 13.
        if code in {"016","017","062","063","064","065","070"}:
            scatter_size=6.4 if len(data)>230 else 9.3
        if code in {"068","069","071"}:
            scatter_size=29
        m="^" if code=="152" else shapes[name] if ord else "o"
        face="none" if code=="152" and j==0 or code in {"063","145"} and j==1 else color
        ax.scatter(x,y,s=scatter_size,c=face,edgecolors=color if face=="none" or code=="063" else "none",
                   alpha=.56 if len(data)>140 else .79,lw=.62,marker=m,rasterized=True,zorder=3)
        if ord and len(x)>=5:
            cov=np.cov(x,y)
            if np.all(np.isfinite(cov)):
                w,u=np.linalg.eigh(cov)
                rot=np.degrees(np.arctan2(u[1,-1],u[0,-1]))
                ax.add_patch(Ellipse((np.mean(x),np.mean(y)),*(3.8*np.sqrt(np.clip(w[::-1],0,None))),
                                     angle=rot,facecolor=hue(color,.035),edgecolor=hue(color,.72),lw=.85,zorder=1))
        if show_fit and code not in {"148","150"} and len(x)>4 and np.ptp(x)>0:
            xfit=np.linspace(x.min(),x.max(),99)
            if code=="149":
                coeff=np.polyfit(np.log(x-x.min()+1),y,1)
                fitted=np.polyval(coeff,np.log(xfit-x.min()+1))
            else:
                coeff=np.polyfit(x,y,1)
                fitted=np.polyval(coeff,xfit)
            ax.plot(xfit,fitted,color=color if len(groups)>1 else "#3A3D44",lw=.86,ls="--" if code in {"147","150"} else "-",zorder=4)
        if code in {"146","150"} and {"xerr","yerr"}.issubset(data.columns):
            if code=="146":
                ax.errorbar(x,y,xerr=np.abs(data.xerr),yerr=np.abs(data.yerr)*75,ls="none",ecolor=hue(color,.56),
                            elinewidth=.58,capsize=2.0,zorder=2)
            else:
                ax.errorbar(np.median(x),np.median(y),xerr=np.std(x)*.30,yerr=np.std(y)*.55,
                            fmt="D",markersize=3.8,color="#24272C",ecolor="#45474B",elinewidth=.76,capsize=2.4,zorder=5)
        if code in {"062","063","064","148","166"} and "label" in data:
            for row in data.loc[data.label.fillna("").astype(str).ne("")].head(4).itertuples():
                ax.annotate(row.label,(row.x,row.y),xytext=(2,3),textcoords="offset points",
                            fontsize=6.7,color=INK,clip_on=True,zorder=6)
    if show_fit and code in {"148","150"} and len(part)>4 and np.ptp(part.x)>0:
        x=part.x.to_numpy(float)
        y=part.y.to_numpy(float)
        fit=np.polyfit(x,y,1)
        grid=np.linspace(x.min(),x.max(),95)
        yfit=np.polyval(fit,grid)
        if code=="148":
            resid=np.std(y-np.polyval(fit,x))
            ax.fill_between(grid,yfit-resid*.48,yfit+resid*.48,fc="#D9DEE2",ec="none",zorder=0)
        ax.plot(grid,yfit,color="#47484D",lw=.95,ls="--" if code=="150" else "-",zorder=2)
    if legend and len(groups)>1:
        simple_legend(ax,names,colors,location="best",size=7.3)
    return names,colors


def scatter(fig,profile,data):
    code=profile["case"]
    if code=="172":
        recovery(fig,profile,data)
        return
    if code in {"016","017","068","069","070","146","152","168"}:
        marginal(fig,profile,data)
        return
    if code in {"166","167"}:
        density(fig,profile,data)
        return
    if code=="151":
        if "x" not in data and {"position","chromosome","q"}.issubset(data):
            d=data.copy()
            d["x"]=pd.factorize(d.chromosome)[0]+pd.to_numeric(d.position,errors="coerce")/(max(1,d.position.max())*1.5)
            d["y"]=-np.log10(d.q.clip(lower=1e-300,upper=1.))
            d["group"]=d.chromosome
            data=d
    phases=code in {"071","147","149","151"}
    panels=grouped(data,"facet") if phases else [("",data)]
    if code=="071" and len(panels)>1:
        side=fig.add_axes((.084,.19,.23,.65))
        s=grouped(panels[0][1],"group")
        values=[d.y.to_numpy() for _,d in s]
        v=side.violinplot(values,showmedians=True,showextrema=False)
        for body,col in zip(v["bodies"],palette(profile,len(s),["#DCCE5B","#BD4D4E"])):
            body.set_facecolor(col);body.set_edgecolor(col);body.set_alpha(.68)
        side.set(xticks=np.arange(len(s))+1,xticklabels=[str(k) for k,_ in s],ylabel="Response")
        axis(side,full=True,small=True)
    if code=="145" and "facet" in data:
        data=data.copy()
        factors=pd.factorize(data.facet)[0]
        if not np.issubdtype(data.x.dtype,np.number):
            data["x"]=factors
    cols={"071":2,"147":2,"149":3,"151":1}.get(code,1)
    area=(.40,.19,.965,.86) if code=="071" and len(panels)>1 else (.13,.16,.94,.89)
    axes=in_frame(fig,len(panels),columns=cols,area=area,gap=(.075,.125))
    for i,((label,part),ax) in enumerate(zip(panels,axes)):
        point_axes(ax,part,profile,code,show_fit=code in {"147","148","149","150"},
                   legend=code in {"063","065","071","145","148","150"} and i==0,ord=code=="071")
        if code in {"062","063","064","065","148"}:
            ax.axhline(0,c="#9B9FA1",ls=":" if code!="063" else "-",lw=.66)
            ax.axvline(0,c="#9B9FA1",ls=":" if code!="063" else "-",lw=.66)
            lim=np.array([max(ax.get_xlim()[0],ax.get_ylim()[0]),min(ax.get_xlim()[1],ax.get_ylim()[1])])
            if code in {"063","064"}:
                ax.plot(lim,lim,color="#606465",ls="--",lw=.65,zorder=0)
            if code in {"064","065"}:
                for v in [-.5,.5]:
                    ax.axvline(v,c="#666A6C",ls="--",lw=.62)
                    ax.axhline(v,c="#666A6C",ls="--",lw=.62)
        if code=="145" and "facet" in part:
            labels=order(part.facet)
            for x in np.arange(len(labels)-1)+.5:
                ax.axvline(x,c="#737677",ls=":",lw=.62)
            ax.set(xticks=np.arange(len(labels)),xticklabels=labels)
            ax.tick_params(axis="x",rotation=42)
        if phases and label:
            if code=="151":
                tag(ax,label,"#E1E4EA")
            else:
                ax.set_title(str(label),fontsize=8.6,pad=4)
        ax.set_xlabel({"062":"Comparison A ($\\log_{2}$ FC)","063":"Comparison A ($\\log_{2}$ FC)","064":"Total RNA ($\\log_{2}$ FC)",
                       "065":"Total RNA ($\\log_{2}$ FC)","071":"NMDS1","145":"Cell population","147":"Predictor",
                       "148":"Tumour enrichment","149":"Duration (weeks)","150":"Energy (eV)","151":"OTU"}.get(code,"X"))
        ax.set_ylabel({"062":"Comparison B ($\\log_{2}$ FC)","063":"Comparison B ($\\log_{2}$ FC)","064":"Associated RNA ($\\log_{2}$ FC)",
                       "065":"PolyRNA ($\\log_{2}$ FC)","071":"NMDS2","145":"MFI","147":"Response","148":"Response index",
                       "149":"Soil concentration","150":"Lifetime (ps)","151":"$\\log_{2}$ fold change"}.get(code,"Y"))
        axis(ax,full=code in {"062","063","064","065","147","148","149","150","151"},small=len(panels)>2)
        if code=="151":
            ax.set_xticks([])
            ax.axhline(0,color="#B1B6BC",lw=.55,zorder=0)
            if i<len(panels)-1:
                ax.set_xlabel("")
        ax.xaxis.set_major_locator(MaxNLocator(5)) if code not in {"145","151"} else None


def marginal(fig,profile,data):
    code=profile["case"]
    top_y=.74 if code not in {"070","152"} else .85
    left=.135
    bottom=.14 if code!="070" else .266
    width=.65 if code!="152" else .73
    h=top_y-bottom
    ax=fig.add_axes((left,bottom,width,h))
    is_ord=code in {"068","069","070"}
    if code=="168":
        for j,(_,part) in enumerate(grouped(data,"group")):
            c=["#457DA8","#BD655C","#79B5A1"][j%3]
            density_panel(ax,part.x,part.y,c)
        names=order(data.group)
        colors=palette(profile,len(names),["#457DA8","#BD655C","#79B5A1"])
    else:
        names,colors=point_axes(ax,data,profile,code,legend=code in {"016","017","068","069","152"},ord=is_ord)
    if is_ord or code=="152":
        ax.axhline(0,c="#969B9F",ls=":" if code=="152" else "-",lw=.64,zorder=0)
        ax.axvline(0,c="#969B9F",ls=":" if code=="152" else "-",lw=.64,zorder=0)
    if code in {"016","017"} and (data.x>0).all() and (data.y>0).all():
        ax.set(xscale="log",yscale="log")
        for j,(_,d) in enumerate(grouped(data,"group")):
            m,b=np.polyfit(np.log10(d.x),np.log10(d.y),1)
            grid=np.geomspace(d.x.min(),d.x.max(),60)
            ax.plot(grid,10**(b+m*np.log10(grid)),c=colors[j],lw=.82,ls="--")
        inset=ax.inset_axes([.57,.09,.38,.26])
        for j,(_,d) in enumerate(grouped(data,"group")):
            m,b=np.polyfit(np.log10(d.x),np.log10(d.y),1)
            r=np.log10(d.y)-b-m*np.log10(d.x)
            bp=inset.boxplot(r,orientation="horizontal",positions=[j],widths=.42,
                             showfliers=False,patch_artist=True)
            bp["boxes"][0].set(fc=hue(colors[j],.49),ec=colors[j])
        inset.set(yticks=[],title="Residuals (log)")
        inset.title.set_fontsize(6.5)
        inset.tick_params(labelsize=5)
        axis(inset,full=True,small=True)
    if code=="152":
        limits=[min(ax.get_xlim()[0],ax.get_ylim()[0]),max(ax.get_xlim()[1],ax.get_ylim()[1])]
        ax.plot(limits,limits,color="#41464A",ls="--",lw=.70,zorder=1)
        upper=ax.inset_axes([.65,.67,.33,.32])
        difference=(data.y-data.x).to_numpy()
        counts,edges=np.histogram(difference,bins=9)
        transform=Affine2D().rotate_deg(-43).translate(.0,.31)+upper.transData
        for j,count in enumerate(counts):
            width=(edges[j+1]-edges[j])/(edges[-1]-edges[0])
            left=(edges[j]-edges[0])/(edges[-1]-edges[0])-.48
            upper.add_patch(Rectangle((left,0),width*.94,count/max(counts.max(),1)*.41,
                                      fc="#F7C0D2",ec="#D92664",lw=.73,transform=transform))
        upper.plot([-.5,.50],[0,0],c=INK,lw=.73,transform=transform)
        upper.set(xlim=(-.62,.55),ylim=(-.05,.92))
        upper.set_axis_off()
    else:
        tx=fig.add_axes((left,.105 if code=="070" else top_y+.023,width,.115 if code=="070" else .137),sharex=ax)
        ty=None if code=="146" else fig.add_axes((left+width+.016,bottom,.141,h),sharey=ax)
        for j,((_,part),c) in enumerate(zip(grouped(data,"group"),colors)):
            if is_ord:
                for target,values,orientation in [(tx,part.x,"horizontal"),(ty,part.y,"vertical")]:
                    if target is None:
                        continue
                    bp=target.boxplot(values,positions=[j+.4],widths=.56,orientation=orientation,
                        patch_artist=True,showfliers=True,flierprops={"marker":".","markersize":2,"alpha":.55})
                    bp["boxes"][0].set(fc=hue(c,.68),ec="#3C4246",lw=.73)
            elif code=="017":
                for target,key in [(tx,"x"),(ty,"y")]:
                    values=np.log10(part[key]) if (part[key]>0).all() else part[key]
                    seq,den=density_1d(values)
                    coords=10**seq if (part[key]>0).all() else seq
                    if len(seq):
                        if key=="x":
                            target.fill_between(coords,den,color=hue(c,.46),edgecolor=c,lw=.56)
                        else:
                            target.fill_betweenx(coords,den,color=hue(c,.46),edgecolor=c,lw=.56)
            else:
                for target,key in [(tx,"x"),(ty,"y")]:
                    if target is None:
                        continue
                    values=part[key].to_numpy()
                    bins=np.geomspace(values.min(),values.max(),22) if code=="016" and values.min()>0 and values.max()>values.min() else 22
                    target.hist(values,bins=bins,orientation="vertical" if key=="x" else "horizontal",
                                facecolor=hue(c,.37),edgecolor=hue(c,.69),lw=.5)
        tx.tick_params(labelbottom=False,labelleft=False,left=False)
        axis(tx,full=is_ord or code=="146",small=True)
        if ty is not None:
            ty.tick_params(labelleft=False,labelbottom=False,bottom=False)
            axis(ty,full=is_ord,small=True)
        if is_ord and code!="070" and ty is not None:
            pos=ty.get_position()
            corner=fig.add_axes([pos.x0,top_y+.024,pos.width,.137])
            corner.text(.5,.51,"Group\ncomparison",ha="center",va="center",fontsize=7.5)
            corner.set(xticks=[],yticks=[])
            axis(corner,full=True)
    labels={"016":("Genome size","Predicted CDS"),"017":("Genome size","Predicted CDS"),
            "068":("PCoA axis 1","PCoA axis 2"),"069":("NMDS1","NMDS2"),"070":("PCo1","PCo2"),
            "146":("Age (Myr)","Transverse velocity"),"152":("PES without stimulation","PES with stimulation"),
            "168":("X value","Y value")}
    ax.set(xlabel=labels[code][0],ylabel=labels[code][1])
    if code=="070":
        ax.xaxis.set_label_position("top")
    axis(ax,full=True,grid=is_ord)


def density(fig,profile,data):
    code=profile["case"]
    panels=grouped(data,"facet") if code=="167" else [("",data)]
    axes=in_frame(fig,len(panels),columns=4,area=(.12,.20,.965,.83))
    colors=palette(profile,len(panels),["#2C6D9D","#584990","#C74636","#4A9873"])
    for i,((label,part),ax) in enumerate(zip(panels,axes)):
        if code=="166":
            density_panel(ax,part.x,part.y,"#383838","line",levels=12)
            point_axes(ax,part,profile,code,legend=True)
            lo,hi=np.quantile(part.x,[.01,.99])
            ax.plot([lo,hi],[lo,hi],ls="--",lw=.75,c="#34373C")
        else:
            density_panel(ax,part.x,part.y,colors[i])
            ax.set_title(str(label),fontsize=8.8)
        ax.set_xlabel("Association" if code=="166" else "−$\\log_{10}$(P value)")
        if i==0:
            ax.set_ylabel("Measurement")
        axis(ax,full=True,small=len(panels)>1)


def recovery(fig,profile,data):
    panels=grouped(data,"facet")
    if len(panels)==1:
        frame=panels[0][1].copy()
        if len(frame)>48:
            frame["__panel"]=np.arange(len(frame))%12
            panels=grouped(frame,"__panel")
    axes=in_frame(fig,len(panels),columns=4,area=(.13,.16,.96,.895),gap=(.075,.13))
    keys=palette(profile,4,["#969A9F","#80A8BD","#9A86AA","#D4A88B"])
    for i,((name,view),ax) in enumerate(zip(panels,axes)):
        values=pd.to_numeric(view.x,errors="coerce").dropna().to_numpy()
        d,w=density_1d(values)
        if len(d):
            ax.fill_between(d,0,w,color=hue(keys[i%4],.49),edgecolor="#555B61",lw=.55)
        ax.set(yticks=[],ylim=(0,1.06))
        axis(ax,full=True,small=True)
        ax.tick_params(labelbottom=False,length=2)
        below=ax.inset_axes([0,-.52,1,.45])
        if len(values):
            rng=np.random.default_rng(321+i)
            pv=np.quantile(values,[.10,.50,.90])
            below.scatter(values[::max(1,len(values)//55)],rng.uniform(-.18,.16,len(values[::max(1,len(values)//55)])),
                          s=4,c="#DA73A2",alpha=.68,lw=0)
            below.plot([pv[0],pv[2]],[0,0],c="#B84784",lw=1.2)
            below.scatter([pv[1]],[0],s=12,color="#B84784",zorder=4)
        below.set(xlim=ax.get_xlim(),ylim=(-.23,.23),yticks=[])
        axis(below,full=True,small=True)
        below.tick_params(labelsize=5.8)
        below.xaxis.set_major_locator(MaxNLocator(4))
