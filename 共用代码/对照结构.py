"""Reference geography, radial networks, trees, ternary diagrams and swimmer layouts."""
from functools import lru_cache
import json
from pathlib import Path

from matplotlib import colormaps
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, PathPatch, Rectangle, Wedge
from matplotlib.path import Path as GraphPath
import numpy as np
import pandas as pd

from 对照基础 import INK, axis, color_map, grouped, hue, order, palette
from 对照矩阵 import colorbar
from 原图版式 import radar_points


GEO_DIR=Path(__file__).resolve().parent/"底图"


@lru_cache(maxsize=2)
def boundaries(china):
    path=GEO_DIR/("natural-earth-china.json" if china else "natural-earth-countries.json")
    features=json.loads(path.read_text(encoding="utf-8"))["features"]
    rings=[]
    for fc in features:
        meta=fc["properties"]
        multi=fc["geometry"]["coordinates"]
        if fc["geometry"]["type"]=="Polygon":
            multi=[multi]
        for poly in multi:
            rings.append((meta["name"],meta["admin"],np.asarray(poly[0])))
    return rings


def map_inputs(code,source,extras,rng):
    china=code in {"100","101"}
    patches=[x[2] for x in boundaries(china) if x[1]!="ATA"]
    bounds=(72,135,18,54) if china else (-172,176,-49,77)
    n={"097":72,"098":47,"099":26,"100":85,"101":170}[code]
    picks=np.c_[rng.uniform(bounds[0],bounds[1],n*55),rng.uniform(bounds[2],bounds[3],n*55)]
    weights=np.zeros(len(picks),dtype=bool)
    for points in patches:
        weights|=GraphPath(points).contains_points(picks)
    good=picks[weights]
    good=good[:n]
    records=[]
    for i,(x,y) in enumerate(good):
        if code in {"097","098","099"}:
            val=rng.dirichlet([.4,.5,.7,.75])*rng.uniform(.3,2.8)
            records.extend((f"Site {i+1}",x,y,f"Class {j+1}",float(v),"Map") for j,v in enumerate(val))
        else:
            records.append((f"Site {i+1}",x,y,f"Class {1+i%5}" if code=="100" else "Samples",
                            rng.uniform(.1,3.2),"Map"))
    return pd.DataFrame(records,columns=["site","x","y","category","value","facet"]),extras


def maps(fig,profile,data,extras):
    code=profile["case"]
    china=code in {"100","101"}
    ax=fig.add_axes((.073,.16,.76 if china else .84,.74))
    ax.set_facecolor("#B6E0EB" if code=="098" else "#FAFCFD" if china and code=="100" else "white")
    colors={
        "097":["#AD025B","#529348","#E29921","#37276A"],
        "098":["#A67B69","#C1CE7B","#4DA495","#E5BF50"],
        "099":["#DBB16A","#658AAE","#4E9A85","#8D648A"],
        "100":["#317B91","#D77268","#68A1A1","#9496AE","#9BB432"],
        "101":["#D98194"],
    }
    supplied=extras.get("boundaries")
    use_supplied=supplied is not None and len(supplied)>5
    land="#D5C5A8" if code=="097" else "#FFFFFF" if code in {"098","099","101"} else "#E9ECE1"
    axcolor="#B0B8BD"
    if use_supplied:
        for _,chunk in grouped(supplied,"segment"):
            ax.add_patch(Polygon(chunk[["x","y"]],closed=True,facecolor=land,edgecolor=axcolor,lw=.46,zorder=0))
    else:
        base=boundaries(china)
        span=palette(profile,6,["#B0BFCE","#E9ECE5","#D6E1D3","#C8DDCC","#E9E2C9","#E8E6E7"])
        for j,(name,admin,coords) in enumerate(base):
            if admin=="ATA":
                continue
            color=span[j%len(span)] if code=="100" else land
            if code=="099" and admin in {"RUS","CHN","CAN","USA","IND","FRA","DEU","BRA","AUS","SWE","ESP","JPN","GBR"}:
                color=colormaps["Blues"](.24+.51*((j*19)%17)/16)
            ax.add_patch(Polygon(coords,closed=True,facecolor=color,edgecolor=axcolor if code!="098" else "#B5D0D9",lw=.36,zorder=0))
    names=order(data.category)
    pal=palette(profile,len(names),colors[code])
    styles=dict(zip(names,pal))
    vmax=max(1e-8,data.groupby("site",sort=False).value.sum().max())
    for _,part in data.groupby("site",sort=False):
        a,b=float(part.x.iloc[0]),float(part.y.iloc[0])
        vals=np.clip(part.value.to_numpy(float),0,None)
        if vals.sum()<=0:
            continue
        strength=np.sqrt(vals.sum()/vmax)
        rad=(.39+1.26*strength if china else .73+4.43*strength)
        t=0.
        for name,v in zip(part.category,vals):
            end=t+360*v/vals.sum()
            ax.add_patch(Wedge((a,b),rad,t,end,facecolor=hue(styles[name],.77),edgecolor="#5B616A",lw=.40))
            t=end
    if use_supplied:
        ax.autoscale()
        ax.margins(.07)
    elif china:
        ax.set(xlim=(70,138),ylim=(15,55))
    else:
        ax.set(xlim=(-178,179),ylim=(-57,84))
    ax.set_aspect("equal")
    if code in {"097","098","101"}:
        ax.set(xticks=[],yticks=[])
        ax.spines[:].set_visible(code=="098")
    else:
        axis(ax,full=True,small=True)
    handles=[PatchColor(c,n) for n,c in zip(names,pal)]
    fig.legend(handles=handles,bbox_to_anchor=(.94,.68) if china else (.58,.055),loc="center right" if china else "lower center",
               frameon=False,ncol=1 if china else min(5,len(names)),fontsize=7.3,handlelength=1.0)
    fig.text(.08,.05,"Made with Natural Earth" if not use_supplied else "Supplied geographic boundaries",fontsize=6.5,color="#67707C")


def PatchColor(c,n):
    return Rectangle((0,0),1,1,color=c,label=str(n))


def radar(fig,profile,data):
    code=profile["case"]
    names=order(data.axis)
    groups=order(data.group)
    if len(names)<3:
        raise ValueError("Radar plots need three distinct axes.")
    work=data.copy()
    if work.duplicated(["axis","group"]).any():
        work=work.groupby(["axis","group"],sort=False,as_index=False).value.mean()
    value0=work.value.min()
    value1=work.value.max()
    if value0<0 or value1>1:
        work.value=(work.value-min(0,value0))/max(value1-min(0,value0),1e-6)
    ax=fig.add_axes((.09,.12,.67,.76) if code=="006" else (.13,.13,.76,.73),aspect="equal",
                    xlim=(-1.48,1.48),ylim=(-1.39,1.38))
    if code=="005":
        ax.add_patch(Circle((0,0),1.05,color="#E9E9E8",zorder=-3))
    colors=palette(profile,len(groups),["#CB792C","#459A84"] if code=="005" else ["#685D8A","#AE7185","#B7B74B"])
    col=colors if code=="006" else [hue(c,.70) for c in colors]
    x,y=radar_points(ax,work,names,col,circle=True,grid=[.25,.50,.75,1.],markers=True)
    for j,(t,vx,vy) in enumerate(zip(names,x,y)):
        angle=np.degrees(np.arctan2(vy,vx))
        rot=angle-90
        if rot<-90: rot+=180
        ax.text(1.135*vx,1.135*vy,str(t),ha="center",va="center",
                rotation=rot if code=="006" else 0,fontsize=7.7 if len(names)>17 else 9.)
    loc="center left" if code=="006" else "upper center"
    anchor=(.94,.48) if code=="006" else (.50,1.08)
    handles=[Line2D([],[],marker="o",ms=4,color=c,label=str(g),lw=1.2) for g,c in zip(groups,colors)]
    ax.legend(handles=handles,loc=loc,bbox_to_anchor=anchor,frameon=False,ncol=1 if code=="006" else len(groups),fontsize=8.5)
    ax.set_axis_off()


def ternary(fig,profile,data):
    code=profile["case"]
    ax=fig.add_axes((.08,.14,.82,.76),aspect="equal")
    angles=np.array([[0.,0.],[1.,0.],[.5,np.sqrt(3)/2]])
    p=data[["A","B","C"]].to_numpy(float)
    keep=np.isfinite(p).all(axis=1)&(p.sum(axis=1)>0)
    p=p[keep]/p[keep].sum(axis=1)[:,None]
    tabl=data.loc[keep].copy()
    xy=p@angles
    tabl[["x","y"]]=xy
    cols=["#4D9C63","#537EB3","#C76C66"]
    for i in range(3):
        a,b=angles[(i+1)%3],angles[(i+2)%3]
        own=angles[i]
        ax.plot([a[0],b[0]],[a[1],b[1]],color=cols[i],lw=.85)
        for t in np.linspace(.2,.8,4):
            l,r=t*own+(1-t)*a,t*own+(1-t)*b
            ax.plot([l[0],r[0]],[l[1],r[1]],color=hue(cols[i],.60),lw=.56,ls=(0,(2,2)))
            dx,dy=l-np.array([.5,.28])
            ax.text(l[0]+.05*dx,l[1]+.08*dy,f"{int(t*100)}",fontsize=6.8,ha="center",va="center",color=cols[i])
    names=grouped(tabl,"group")
    pal=palette(profile,len(names),["#5089B7","#529966","#DE9944"] if code=="079" else None)
    for i,((name,d),col) in enumerate(zip(names,pal)):
        size=23 if code not in {"082","083"} else np.clip(d["size"].to_numpy() if "size" in d else 25,10,240)*1.4
        if code=="081" and "age" in d:
            dots=ax.scatter(d.x,d.y,s=22,c=d.age,cmap="Spectral_r",vmin=30,vmax=90,lw=.45,edgecolors="#A3A3A0",alpha=.89)
        else:
            ax.scatter(d.x,d.y,s=size,c=col,alpha=.71,lw=.49,edgecolors="white",label=name)
    axis_names={"079":["EPI","PrE","TE"],"080":["Th2 state","Th17 state","Th1 state"],
                "081":["Th2 state","Th17 state","Th1 state"],"082":["Root","Rhizosphere","Nodule"],
                "083":["CK","NPKM","NPK"]}[code]
    for (x,y),lab,c in zip(angles,axis_names,[cols[1],cols[0],cols[2]]):
        ax.text(x,y+(.07 if y>0 else -.085),lab,ha="center",va="center",color=c,fontweight="bold",fontsize=9.5)
    if code=="081" and "age" in tabl and len(tabl):
        colorbar(fig,dots,(.83,.49,.018,.24),"Age")
    else:
        ax.legend(loc="lower center" if code=="083" else "upper right",
                  bbox_to_anchor=(.57,-.11) if code=="083" else (.00+.99,.93),
                  ncol=min(4,len(names)) if code=="083" else 1,frameon=False,fontsize=7.7,handlelength=1.0)
    ax.set(xlim=(-.13,1.13),ylim=(-.17,1.01))
    ax.set_axis_off()


def swimmer(fig,profile,data):
    code=profile["case"]
    rows=data.sort_values(["group","end"] if code=="085" else ["end"],ascending=False,kind="stable")
    subjects=order(rows.subject)
    names=order(rows.group)
    colors=palette(profile,len(names),["#4B78A1","#AB555C","#70A99C","#D0AB6C"])
    p=np.arange(len(subjects))[::-1]
    ax=fig.add_axes((.245,.196,.60,.715))
    side=fig.add_axes((.09,.196,.137,.715),sharey=ax)
    for j,(subject,d) in enumerate(rows.groupby("subject",sort=False)):
        for k,row in enumerate(d.itertuples()):
            color=colors[names.index(row.group)]
            y=p[j]
            ax.barh(y,row.end-row.start,height=.72 if code!="086" else .43,left=row.start,
                    color=hue(color,.54 if code=="085" else .75),ec="#3A454B",lw=.45)
            if hasattr(row,"event_at") and pd.notna(row.event_at):
                ax.scatter(row.event_at,y,s=17,c=INK,marker=["o","D","^"][k%3],zorder=5,
                           edgecolors="#F1F1F1",linewidths=.35)
            if getattr(row,"ongoing",False) in {True, "True","true",1}:
                ax.annotate("",(row.end+(row.end-row.start)*.035,y),(row.end,y),
                            arrowprops={"arrowstyle":"-|>","color":color,"lw":.7})
            for l,value in enumerate([row.group, "ongoing" if getattr(row,"ongoing",False) else "observed"]):
                cc=palette(profile,6)[(names.index(row.group)*2+l)%6]
                if pd.notna(value):
                    side.add_patch(Rectangle((l-.43,y-.34),.85,.67,fc=hue(cc,.73),lw=.25,ec="#646973"))
    ax.set(yticks=[],xlabel="Time (months)" if code!="086" else "Time from baseline (days)",
           ylim=(-.5,len(p)-.5))
    axis(ax,grid=code=="086")
    side.set(yticks=p,yticklabels=subjects,xlim=(-.7,1.55),xticks=[0,1],xticklabels=["Group","Status"])
    side.tick_params(axis="y",labelsize=5.8 if len(subjects)>21 else 7.0,length=0)
    side.tick_params(axis="x",rotation=67,labelsize=7.5)
    side.spines[:].set_visible(False)
    fig.legend(handles=[PatchColor(c,k) for k,c in zip(names,colors)],loc="lower center",bbox_to_anchor=(.59,.055),
               ncol=min(5,len(names)),fontsize=7.6,frameon=False)


def make_network(code,rng):
    n=65 if code in {"120","121","169"} else 42
    labels=[f"Node {i+1:02}" for i in range(n)]
    group=[i//max(1,n//7) for i in range(n)]
    rows=[]
    for j in range(n):
        candidates=[k for k in range(j+1,n) if group[k]==group[j] or (k-j)%17==0]
        if candidates:
            for k in rng.choice(candidates,min(len(candidates),2+(j%3)),replace=False):
                rows.append((labels[j],labels[int(k)],rng.uniform(.12,1.)))
    rows.extend((labels[i],labels[i+1],rng.uniform(.24,.94)) for i in range(n-1))
    return pd.DataFrame(rows,columns=["source","target","weight"])


def arcs(fig,profile,data):
    code=profile["case"]
    nodes=list(dict.fromkeys([*data.source,*data.target]))
    n=len(nodes)
    if not n:
        raise ValueError("At least one edge is required.")
    ax=fig.add_axes((.105,.107,.79,.79),aspect="equal",xlim=(-1.43,1.43),ylim=(-1.43,1.43))
    angles=np.pi/2-2*np.pi*np.arange(n)/n
    points=np.c_[np.cos(angles),np.sin(angles)]
    lookup={lab:i for i,lab in enumerate(nodes)}
    classes=np.arange(n)*7//n
    colors=palette(profile,7)
    counts=pd.concat([data[["source","weight"]].rename(columns={"source":"node"}),
                      data[["target","weight"]].rename(columns={"target":"node"})]).groupby("node").weight.apply(lambda s:abs(s).sum())
    size=counts.reindex(nodes).to_numpy()
    size=size/max(size.max(),1e-6)
    width=360/n
    for edge in data.itertuples():
        i,j=lookup[edge.source],lookup[edge.target]
        a,b=points[[i,j]]
        weights=.30 if code=="169" else .49
        patch=PathPatch(GraphPath([a,a*weights,b*weights,b],[1,4,4,4]),facecolor="none",
                        edgecolor=colors[classes[i]],lw=.21+1.12*min(1,abs(edge.weight)),alpha=.34)
        ax.add_patch(patch)
    for i,(x,y) in enumerate(points):
        theta=np.degrees(angles[i])
        c=colors[classes[i]]
        ax.add_patch(Wedge((0,0),1.064,theta-width*.47,theta+width*.47,width=.06,fc=c,ec="white",lw=.25))
        if code in {"120","169"}:
            w=.06+.13*size[i]
            ax.add_patch(Wedge((0,0),1.09+w,theta-width*.41,theta+width*.41,width=w,fc=hue(c,.72),ec=c,lw=.25))
        elif code=="121":
            loc=1.09+.07*size[i]
            ax.scatter([x*loc],[y*loc],s=10+104*size[i],c=c,alpha=.62,lw=0)
        if n<22 or i%max(1,n//46)==0:
            rot=theta
            if np.cos(angles[i])<0:
                rot+=180
            ax.text(x*1.27,y*1.27,str(nodes[i]),ha="center",va="center",color=c if code!="169" else INK,
                    rotation=rot,fontsize=5.7 if n>30 else 7.0)
    ax.set_axis_off()


def network_with_volcano(fig,profile,data,extras):
    code=profile["case"]
    left=fig.add_axes((.091,.175,.32,.67))
    right=fig.add_axes((.49,.135,.47,.72),aspect="equal")
    genes=extras.get("genes")
    if genes is not None:
        q=genes.q.clip(lower=1e-300,upper=1)
        v=-np.log10(q)
        x=genes.effect
        colors=np.where(x>0.46,"#AF4055",np.where(x<-.46,"#5C8BA8","#B1B1B4")) if code=="055" else np.where(x>.46,"#8B4A9F","#747478")
        if code=="055":
            x,v=v,x
        left.scatter(x,v,c=colors,s=10,lw=0,alpha=.59,rasterized=True)
        left.set(xlabel="−$\\log_{10}$ adjusted P" if code=="055" else "$\\log_{2}$ fold change",
                 ylabel="$\\log_{2}$ fold change" if code=="055" else "−$\\log_{10}$ P")
    axis(left,full=True,small=True)
    nodes=list(dict.fromkeys([*data.source,*data.target]))
    n=len(nodes)
    if n==0:
        return
    rng=np.random.default_rng(int(code))
    chunks=np.arange(n)*6//max(n,1)
    theta=np.linspace(np.pi*.05,np.pi*2.05,7)[:6]
    pivots=np.c_[np.cos(theta)*.81,np.sin(theta)*.62]
    points=pivots[chunks]+rng.normal(0,.14,size=(n,2))
    ids={name:j for j,name in enumerate(nodes)}
    lines=np.array([(points[ids[e.source]],points[ids[e.target]]) for e in data.itertuples()])
    right.add_collection(LineCollection(lines,colors="#A9ADB1",alpha=.42,linewidths=.59))
    for j in range(6):
        choose=chunks==j
        c=color_map(["#C6ADF1","#5B419B","#2C2272"])(j/5) if code=="055" else color_map(["#454348","#754A93","#C998D8"])(j/5)
        xy=points[choose]
        if len(xy):
            right.scatter(xy[:,0],xy[:,1],s=rng.uniform(15,90,len(xy)),c=[c],edgecolors="#F5F5F5",lw=.51,zorder=3)
            idx=np.argmin(np.linalg.norm(xy-pivots[j],axis=1))
            right.annotate(str(np.asarray(nodes)[choose][idx]),xy[idx],xytext=(3,6),textcoords="offset points",fontsize=6.5)
    right.set(xlim=(-1.25,1.30),ylim=(-1.00,1.00))
    right.set_axis_off()
    if code=="055":
        from 对照基础 import tag
        tag(left,"Comparison","#D5ACBF")
        tag(right,"Enrichment network","#D5ACBF")



def flow(fig,profile,data):
    from collections import defaultdict
    code=profile["case"]
    if not np.isfinite(data.weight).all() or data.weight.le(0).any():
        raise ValueError("Flow weights must be positive.")
    stages=sorted(data.stage.unique())
    if stages!=list(range(len(stages))):
        raise ValueError("Flow stage numbers must be consecutive starting at zero.")
    grouped=data.groupby(["stage","source","target"],sort=False,as_index=False).weight.sum()
    incoming=grouped.groupby(["stage","target"],sort=False).weight.sum()
    outgoing=grouped.groupby(["stage","source"],sort=False).weight.sum()
    names={}
    for row in grouped.itertuples():
        for key,node in [(row.stage,row.source),(row.stage+1,row.target)]:
            if key not in names:
                names[key]=[]
            if node not in names[key]:
                names[key].append(node)
    colors=palette(profile,max(sum(map(len,names.values())),1))
    ax=fig.add_axes((.135,.12,.69 if code!="041" else .75,.79))
    total=max(sum(max(outgoing.get((lev,n),0),incoming.get((lev-1,n),0)) for n in keys)
              for lev,keys in names.items())
    factor=.80/max(total,1e-12)
    coords={}
    node_color={}
    idx=0
    w=.13 if code=="041" else .042
    labels=["Species","Specificity","Brightness"] if code=="041" else []
    for stage,keys in names.items():
        gap=.16/max(1,len(keys)-1) if code!="041" else .018
        height=sum(factor*max(outgoing.get((stage,n),0),incoming.get((stage-1,n),0)) for n in keys)
        start=(1.-height-gap*(len(keys)-1))*.5
        for node in keys:
            h=factor*max(outgoing.get((stage,node),0),incoming.get((stage-1,node),0))
            if h==0:
                continue
            center=start+h*.5
            col=colors[idx%len(colors)]
            idx+=1
            coords[(stage,node)]=(start,h)
            node_color[(stage,node)]=col
            ax.add_patch(Rectangle((stage-w,start),2*w,h,color=col,lw=.69 if code=="041" else .20,
                                   ec=INK if code=="041" else hue(INK,.45),zorder=4))
            if code=="041":
                ax.text(stage,center,str(node),ha="center",va="center",fontsize=8,color=INK,zorder=5,clip_on=True)
            elif h>.009 or len(keys)<11:
                side=-1 if stage==0 else 1
                ax.text(stage+side*(w+.013),center,str(node),ha="right" if side<0 else "left",va="center",
                        fontsize=7.5 if len(keys)<9 else 5.9,zorder=5)
            start+=h+gap
        if stage<len(labels):
            ax.text(stage,1.032,labels[stage],va="bottom",ha="center",fontsize=9,fontweight="bold")
    a_seen=defaultdict(float)
    b_seen=defaultdict(float)
    for row in grouped.itertuples():
        akey=(row.stage,row.source)
        bkey=(row.stage+1,row.target)
        y0=coords[akey][0]+a_seen[akey]
        y1=coords[bkey][0]+b_seen[bkey]
        x0=row.stage+w
        x1=row.stage+1-w
        h=row.weight*factor
        a_seen[akey]+=h
        b_seen[bkey]+=h
        slope=.43*(x1-x0)
        verts=[(x0,y0),(x0+slope,y0),(x1-slope,y1),(x1,y1),
               (x1,y1+h),(x1-slope,y1+h),(x0+slope,y0+h),(x0,y0+h),(x0,y0)]
        codes=[1,4,4,4,2,4,4,4,79]
        body=GraphPath(verts,codes)
        if code=="041":
            ax.add_patch(PathPatch(body,fc=hue(node_color[akey],.42),ec="none",zorder=1))
        else:
            patch=PathPatch(body,fc="none",ec="none")
            ax.add_patch(patch)
            source=np.array(hue(node_color[akey],.36))
            target=np.array(hue(node_color[bkey],.36))
            t=np.linspace(0,1,28)[None,:,None]
            rgba=source*(1-t)+target*t
            img=ax.imshow(rgba,extent=(x0,x1,min(y0,y1)-.003,max(y0,y1)+h+.003),
                          aspect="auto",origin="lower",zorder=1,interpolation="bilinear")
            img.set_clip_path(patch)
    ax.set(xlim=(-.185,len(stages)+.33),ylim=(-.03,1.075))
    ax.set_axis_off()
