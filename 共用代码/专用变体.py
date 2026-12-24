"""Editable reconstructions for cases where the public archive has no code."""
from itertools import cycle
import re

from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, PathPatch, Rectangle, Wedge
from matplotlib.path import Path as MplPath
from matplotlib.tri import Triangulation
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

INK="#292929"
BASE=("#365994","#7A9A4F","#C24952","#E39C37","#53A694","#884D9E","#317EA2",
      "#DAC34B","#89483E","#A3A3A3","#C77492","#258178")


def sampled(key):
    """Return primary and auxiliary synthetic inputs for a website case."""
    rng=np.random.default_rng(np.random.SeedSequence([271,int(key)]))
    if key in {"012","058","059"}:
        if key=="012":
            x=np.clip(rng.normal(0,.23,1700),-.98,.98)
            y=rng.gamma(1.1,.72,len(x))+7.5*np.abs(x)
            xx=np.linspace(-.54,-.31,22)+rng.normal(0,.014,22)
            yy=np.linspace(1.6,5.6,22)+rng.normal(0,.22,22)
            x=np.r_[x,xx]
            y=np.r_[y,yy]
            label=[""]*1700+[f"G{i+1:02d}" for i in range(22)]
        else:
            size=1650
            if key=="058":
                x=np.clip(rng.laplace(0,.76,size),-5.5,5.5)
                y=np.clip(rng.gamma(1.42,.92,size)+.34*np.abs(x),0,6.6)
            else:
                x=np.clip(rng.normal(0,4.7,size),-22,22)
                y=np.clip(rng.gamma(1.27,.88,size)+.16*np.abs(x),0,4.75)
            label=[""]*size
            for j in np.argsort(abs(x)*y)[-12:]:
                label[j]=f"G{j+1:04d}"
        d=pd.DataFrame({"effect":x,"p":10**(-y),"label":label})
        terms=pd.DataFrame([("low" if a==0 else "high",f"Pathway {a*6+i+1}",
                            10.**(-(4.4+a*1.2-i*.56)),f"G{i+1:02d}, G{i+7:02d}")
                           for a in range(2) for i in range(6)],columns=["direction","term","p","genes"])
        return d,{"terms":terms}
    if key in {"013","014","015","073","074"}:
        if key=="015":
            x=np.r_[rng.gamma(.65,2.6,31),[4.6,7.9,11.1,16.3,29,87]]
            y=np.r_[rng.gamma(.90,4.0,31),[37,27,15,32,48,68]]
            label=[""]*31+[f"G{i+1:02d}" for i in range(6)]
            return pd.DataFrame({"x":x,"y":y,"group":"All","label":label}),{}
        if key=="013":
            labels=["Nontumor","Fibrosis low","Fibrosis high","Cirrhosis","Dysplastic low","Dysplastic high","T1","T2","T3/4","Mixed"]
            means=[(-16,13),(-14,10),(-12,16),(-11,12),(-5,4),(0,5),(7,-2),(14,4),(23,6),(33,14)]
            scale=[(4.2+j*.8,4.7+j*.8) for j in range(len(labels))]
            count=14
        elif key=="014":
            labels=["Type A","Type B","Type C","Type D","Type E","Type F"]
            means=[(-.055,-.022),(-.041,.012),(-.007,-.007),(.006,-.019),(.027,-.036),(.019,-.027)]
            scale=[(.019,.018),(.012,.027),(.012,.018),(.013,.015),(.012,.011),(.012,.013)]
            count=155
        elif key=="073":
            labels=["Tumor cells","Macrophages","Neutrophils","Stromal cells","T cells","Vasculature",
                    "Low count","Dendritic cells","NK cells","Plasma cells","B cells"]
            means=[(5,.6),(-3,-1.5),(-1,.4),(-6,-2.6),(-7,3),(-4,-5),(-2,2),(-5,1),(-5,4),(-8,-1),(-10,.8)]
            scale=[(2.44,1.48),(1.28,1.01),(1.01,.7),(1.14,1.01),(.96,.77),(1.04,.73),(.66,.69),(.61,.52),(.53,.50),(.71,.49),(.47,.51)]
            count=2600
        else:
            labels=["CD8 Tissue resident","CD8 NK-like","CD8 Stem-like","CD8 IFN-responsive","CD8 Early activated",
                    "CD8 Chemokine producing","CD8 Undefined","CD8 Proliferative","CD4 Tissue resident","CD4 T regulatory"]
            means=[(-3,-.2),(-3.65,1.26),(-1.1,1.69),(-.28,.91),(-.75,-.05),(1.1,-.66),(.85,-1.65),(-1.6,-2.33),(2.46,.98),(3.18,-.17)]
            scale=[(1,.6),(.75,.58),(1.1,.51),(.9,.6),(.88,.61),(1.1,.67),(1.1,.73),(.96,.52),(.99,.56),(.77,.51)]
            count=2300
        frames=[]
        for j,(group,center,spread) in enumerate(zip(labels,means,scale)):
            coords=rng.normal(center,spread,size=(count,2))
            if key in {"073","074"}:
                good=np.linalg.norm((coords-center)/spread,axis=1)<2.05
                coords=coords[good]
            f=pd.DataFrame({"x":coords[:,0],"y":coords[:,1],"group":group,"label":""})
            if key=="014" and j>=2:
                f.loc[f.index[3],"label"]=f"S{j+1:02d}"
            frames.append(f)
        return pd.concat(frames,ignore_index=True),{}
    if key in {"102","103","104"}:
        border=MplPath([(115,31.1),(116,30.3),(117.4,30.1),(118.3,30.6),(119,32.1),(118.6,33),
                        (117.9,34.2),(116.7,34.8),(115.6,34.3),(115.1,33.6),(115,31.1)])
        step=0.67 if key in {"102","103"} else .24
        grid=np.array([(x,y) for x in np.arange(115,119.45,step) for y in np.arange(30,35,step)])
        grid=grid[border.contains_points(grid)]
        records=[]
        for k in range(4):
            nx=grid[:,0]-116.8
            ny=grid[:,1]-32.1
            rain=np.exp(-((nx-.4*np.sin(k))**2+(ny-.8*np.cos(k))**2)/3.)
            runoff=np.exp(-((nx-.45*np.cos(k))**2+(ny+.75)**2)/2.8)
            rough=.07 if key=="104" else .19
            rain=np.clip(rain+rng.normal(0,rough,len(grid)),0,1)
            runoff=np.clip(runoff+rng.normal(0,rough,len(grid)),0,1)
            records.extend(zip([f"Event {k+1:02d}"]*len(grid),grid[:,0],grid[:,1],rain,runoff))
        return pd.DataFrame(records,columns=["event","x","y","rainfall","runoff"]),{}
    if key in {"106","107"}:
        records=[]
        edges=[]
        for group in (["Enrichment"] if key=="106" else ["Group A","Group B"]):
            for i in range(7 if key=="106" else 8):
                theta=2*np.pi*i/(7 if key=="106" else 8)
                center=np.array([np.cos(theta),np.sin(theta)])*.72
                n=(13 if key=="106" else (31 if group=="Group A" else 18))
                points=rng.normal(center,.20,size=(n,2))
                for j,(x,y) in enumerate(points):
                    key_node=f"{i+1}.{j+1}"
                    records.append((group,key_node,x,y,f"Class {i+1}",rng.beta(1.5,6),rng.normal(0,1.12),
                                    f"Pathway {i+1}" if j==0 else ""))
            group_rows=[r for r in records if r[0]==group]
            coords=np.asarray([(r[2],r[3]) for r in group_rows])
            neighbors=cKDTree(coords).query(coords,k=5 if key=="106" else 9)[1]
            for i,indices in enumerate(neighbors):
                for j in indices[1:]:
                    if i<j:
                        edges.append((group,group_rows[i][1],group_rows[j][1],rng.uniform(.3,1.0)))
        return (pd.DataFrame(records,columns=["group","node","x","y","category","pi","zi","label"]),
                {"edges":pd.DataFrame(edges,columns=["group","source","target","weight"])})
    if key=="119":
        sectors=["H₂O₂","O₂⁻","MDA","SOD","CAT","POD","APX","GSH","GSSG","GR","GPX"]
        data=[(s,t,v,err) for j,s in enumerate(sectors)
              for i,t in enumerate(["CK","Cd","GSH","GSH+Cd"])
              for v,err in [(rng.uniform(.26,.88)*(1+.03*j),rng.uniform(.025,.075))]]
        return pd.DataFrame(data,columns=["sector","group","value","error"]),{}
    if key=="126":
        sectors=["brain","liver","spleen","muscle","artery","pancreas","heart","esophagus",
                 "skin","colon","nerve","ovary","lung","stomach","bone marrow","adipose",
                 "kidney","adrenal","prostate","thyroid","bladder"]
        sizes=[110,104,90,55,33,28,25,22,21,19,18,17,16,15,14,13,12,12,11,10,10]
        records=[]
        for j,(name,n) in enumerate(zip(sectors,sizes)):
            for i in range(n):
                v=np.clip(rng.beta(2,3)+.11*np.sin(i/6),0,1)
                records.append((name,i,v,str(1+rng.integers(4))))
        return pd.DataFrame(records,columns=["sector","position","value","level"]),{}
    if key=="158":
        days=[0,7,14,21,28,35]
        profiles=[[0,2,6,10,19,28],[0,3,8,14,24,38],[0,1,4,6,14,25],[0,1,2,4,9,17]]
        groups=["Group A","Group B","Group C","Group D"]
        observations=[(g,day,max(0,rng.normal(center,.55+.06*day)),i)
                      for g,profile in zip(groups,profiles)
                      for i in range(12)
                      for day,center in zip(days,profile)]
        return pd.DataFrame(observations,columns=["group","day","value","replicate"]),{}
    raise KeyError(key)


def add_axes(fig,rect, **options):
    ax=fig.add_axes(rect,**options)
    ax.tick_params(direction="out",labelsize=8,width=.7,length=3,pad=2.3)
    for spine in ax.spines.values():
        spine.set_linewidth(.70)
        spine.set_color(INK)
    return ax


def frame(ax,full=False):
    ax.spines[["top","right"]].set_visible(full)
    ax.grid(False)


def palette_for(profile, groups):
    colors=re.findall(r"#[0-9a-fA-F]{8}(?![0-9a-fA-F])|#[0-9a-fA-F]{6}(?![0-9a-fA-F])",
                      profile.get("colors",""))
    palette=colors if len(colors)>=len(groups) else colors+list(BASE)
    return dict(zip(groups,cycle(palette)))


def connect_zoom(fig, main, detail, window, color, *, kind="right"):
    xmin,xmax,ymin,ymax=window
    main.add_patch(Rectangle((xmin,ymin),xmax-xmin,ymax-ymin,fill=False,
                             ec=color,lw=.78,ls=(0,(4,3)),zorder=5))
    detail.set(xlim=(xmin,xmax),ylim=(ymin,ymax))
    if kind=="left":
        pairs=(((xmin,ymin),(1,0)),((xmin,ymax),(1,1)))
    elif kind=="below":
        pairs=(((xmin,ymax),(0,1)),((xmax,ymax),(1,1)))
    else:
        pairs=(((xmax,ymin),(0,0)),((xmax,ymax),(0,1)))
    for a,b in pairs:
        fig.add_artist(ConnectionPatch(a,b,"data","axes fraction",axesA=main,axesB=detail,
                       ec=color,lw=.75,alpha=.86,ls=(0,(4,3)),zorder=2))


def zoom_plot(fig, key, data, profile):
    rectangles={
        "012":((.105,.15,.45,.80),(.615,.23,.32,.67)),
        "013":((.58,.37,.365,.53),(.03,.41,.46,.45)),
        "014":((.085,.10,.75,.88),(.595,.15,.36,.80)),
        "015":((.42,.66,.37,.31),(.18,.11,.75,.38)),
    }
    main,detail=[add_axes(fig,r) for r in rectangles[key]]
    detail.set_zorder(main.get_zorder()+1)
    window={"012":(-.55,-.30,1.2,5.75),"013":(-19,23,-9,22),
            "014":(-.035,.01,-.037,.004),"015":(0,20,0,50)}[key]
    if key=="012":
        d=data.copy()
        d["x"]=d.effect
        d["y"]=-np.log10(d.p.clip(lower=1e-300,upper=1))
        d["group"]=np.where(d.x.lt(-.3)&d.y.gt(1.3),"Significant","Other")
    else:
        d=data
    names=list(d.group.drop_duplicates())
    colors=palette_for(profile,names)
    if key=="012":
        colors={"Significant":"#A6447C","Other":"#7A7A7A"}
    marks=("o","s","^","D","o","s")
    for j,(name,part) in enumerate(d.groupby("group",sort=False)):
        color=colors[name]
        mask=part.x.between(*window[:2])&part.y.between(*window[2:])
        active=part.loc[mask]
        m=marks[j%len(marks)] if key=="014" else "o"
        main.scatter(part.x,part.y,c=color,marker=m,s={"012":11,"013":49,"014":12,"015":24}[key],
                     lw=0,alpha=.20 if key=="014" or name=="Other" else .85,
                     label="Non-significant" if key=="012" and name=="Other" else name,rasterized=True)
        detail.scatter(active.x,active.y,c=color,marker=m,s={"012":38,"013":132,"014":36,"015":45}[key],
                        edgecolors=INK if key=="014" else "none",lw=.45,alpha=.89,rasterized=True)
        if "label" in active:
            for k,g in enumerate(active.loc[active.label.fillna("").ne("")].itertuples()):
                detail.annotate(str(g.label),(g.x,g.y),xytext=(3,4+4*(k%2)),
                                textcoords="offset points",fontsize=6.7,clip_on=True)
    orientation="left" if key=="013" else "below" if key=="015" else "right"
    stroke="#B54A70" if key=="012" else "#4B4B4B"
    connect_zoom(fig,main,detail,window,stroke,kind=orientation)
    if key=="012":
        main.set(xlim=(-1,1),ylim=(0,15),xlabel="Effect size",ylabel=r"$-\log_{10}(P)$")
        main.axvline(-.3,color="#999999",ls="--",lw=.6)
        main.axhline(1.3,color="#999999",ls="--",lw=.6)
        detail.axhline(1.3,color="#999999",ls="--",lw=.6)
        handles,labels=main.get_legend_handles_labels()
        main.legend(handles[::-1],labels[::-1],loc="upper left",ncol=2,fontsize=11.5,
                    frameon=False,markerscale=1.8,handletextpad=.25,columnspacing=.85)
        for spine in detail.spines.values():
            spine.set_color(stroke)
    elif key in {"013","014"}:
        main.set(xlabel="PC1",ylabel="PC2")
        if key=="013":
            main.set(xlim=(-22,48),ylim=(-27,43))
            main.legend(loc="upper center",bbox_to_anchor=(-.49,-.20),ncol=3,
                        fontsize=12.5,frameon=False,markerscale=1.25,handletextpad=.35,columnspacing=1.1)
            detail.set(xticks=[],yticks=[])
        else:
            detail.set(xticks=[],yticks=[])
    else:
        for ax in (main,detail):
            ax.set(xlabel="Neuropeptide (%)",ylabel="Cognate receptor (%)")
        main.set(xlim=(0,100),ylim=(0,80))
    frame(main,key=="013")
    frame(detail,key!="015")


def inset_volcano(fig, key, data, terms):
    main=add_axes(fig,(.10,.085,.87,.535))
    left=add_axes(fig,(.10,.70,.37,.24))
    right=add_axes(fig,(.57,.70,.40,.24))
    effect=data.effect.to_numpy(float)
    score=-np.log10(data.p.to_numpy(float).clip(1e-300,1))
    limit=float(max(np.max(np.abs(effect))*1.08,3))
    ymax=float(max(score.max()*1.09,3))
    if key=="059":
        boundary=9/(np.abs(effect)+.35)
        xx=np.linspace(.36,limit,240)
        for sign in (-1,1):
            main.plot(sign*xx,9/(xx+.35),color=INK,lw=.9,ls=(0,(2.2,2)))
    else:
        boundary=np.where(np.abs(effect)>.55,1.3,np.inf)
        for x in (-.55,.55):
            main.axvline(x,color=INK,lw=.7,ls="--")
        main.axhline(1.3,color=INK,lw=.7,ls="--")
        main.axvspan(-limit,-.55,color="#E7BBC5",alpha=.25,zorder=-1)
        main.axvspan(.55,limit,color="#BCC6D0",alpha=.35,zorder=-1)
    highlight=score>boundary
    colors=("#A9D5E1","#CCB4CE") if key=="059" else ("#C9212A","#C9212A")
    main.scatter(effect[~highlight],score[~highlight],s=20,c="#656565",alpha=.56,lw=0,rasterized=True)
    for side,color in zip((-1,1),colors):
        use=highlight & (np.sign(effect)==side)
        main.scatter(effect[use],score[use],s=26,c=color,alpha=.82,lw=0,rasterized=True)
    if key=="058":
        inside=(np.abs(effect)<.55) & (score>1.3)
        main.scatter(effect[inside],score[inside],s=23,c="#65A7CC",alpha=.77,lw=0,rasterized=True)
    if "label" in data:
        for j,row in enumerate(data.loc[data.label.fillna("").ne("")].head(12).itertuples()):
            main.annotate(row.label,(row.effect,-np.log10(max(row.p,1e-300))),xytext=(4,4+(j%2)*5),
                          textcoords="offset points",fontsize=6.6,clip_on=True)
    main.set(xlim=(-limit,limit),ylim=(0,ymax),xlabel=r"$\log_2(FC)$",ylabel=r"$-\log_{10}(P)$")
    frame(main)
    for ax,key_dir,color in zip((left,right),("low","high"),("#AACFDB","#CDB8CF") if key=="059" else ("#DCA8B5","#AFBCC9")):
        rows=terms.loc[terms.direction.eq(key_dir)].reset_index(drop=True)
        yy=np.arange(len(rows))
        values=-np.log10(rows.p.to_numpy(float).clip(1e-300,1))
        ax.barh(yy,values,height=.53,color=color,edgecolor="none")
        for y,r in enumerate(rows.itertuples()):
            ax.text(max(values,default=1)*.017,y-.02,r.term,fontsize=8.2,fontweight="bold",va="center")
            if hasattr(r,"genes"):
                ax.text(max(values,default=1)*.017,y+.33,str(r.genes),fontsize=6.6,color="#555555",va="center")
        ax.set(yticks=[],ylim=(len(yy)-.43,-.60),xlabel=r"$-\log_{10}(P)$")
        frame(ax)


def labelled_umap(fig,key,data,profile):
    ax=add_axes(fig,(.09,.19,.88,.64))
    groups=list(data.group.drop_duplicates())
    colors=palette_for(profile,groups)
    for n,g in enumerate(groups):
        d=data.loc[data.group.eq(g)]
        color=colors[g]
        point_size=6.2 if key=="073" else 4.1
        ax.scatter(d.x,d.y,s=point_size,c=color,alpha=.62 if key=="073" else .41,
                   linewidths=0,rasterized=True)
        midpoint=d[["x","y"]].median()
        nudge=(3+((n*3)%5)*2, -4 if n%2 else 5)
        ax.annotate(g,tuple(midpoint),xytext=nudge,textcoords="offset points",
                    ha="center",va="center",fontsize=10.4,fontweight="bold",
                    color="white" if np.dot(to_rgba(color)[:3],[.2126,.7152,.0722])<.42 else INK,
                    bbox={"boxstyle":"round,pad=.2","fc":color,"ec":INK,"alpha":.82,"lw":.55})
    ax.set(xlabel="umap_1",ylabel="umap_2")
    ax.margins(.045)
    frame(ax)



def map_layers(fig,key,data,profile):
    upper=LinearSegmentedColormap.from_list("rain",["#E5F3FB","#6EA8CF","#164C86"])
    lower=LinearSegmentedColormap.from_list("runoff",["#F9E4AB","#F69C58","#A92731"])
    tables=list(data.groupby("event",sort=False))
    if len(tables)>4:
        raise ValueError("This layout supports at most four events.")
    coords=[(.02,.49),(.44,.49),(.02,.04),(.44,.04)]
    normalizers=[]
    for column in ["rainfall","runoff"]:
        lo,hi=data[column].min(),data[column].max()
        normalizers.append(Normalize(lo,hi if hi>lo else lo+1))
    for (caption,table),(left,bottom) in zip(tables,coords):
        ax=fig.add_axes([left,bottom,.43,.45],projection="3d")
        triangulation=Triangulation(table.x.to_numpy(),table.y.to_numpy())
        xy=table[["x","y"]].to_numpy()[triangulation.triangles]
        for column,height,cmap,norm in zip(["runoff","rainfall"],[.06,.75],
                                           [lower,upper],normalizers[::-1]):
            values=table[column].to_numpy()[triangulation.triangles].mean(axis=1)
            z=np.full(xy.shape[:-1]+(1,),height)
            color=cmap(norm(values))
            meshes=np.concatenate([xy,z],axis=2)
            ax.add_collection3d(Poly3DCollection(meshes,facecolors=color,
                edgecolors=color if key=="104" else "#FFFFFF60",
                linewidths=.1 if key=="104" else .22))
        ax.set(xlim=(data.x.min(),data.x.max()),ylim=(data.y.min(),data.y.max()),zlim=(0,1.01))
        ax.set_box_aspect((1,1.15,.55))
        angles={"102":(24,-55),"103":(28,-65),"104":(26,-57)}
        ax.view_init(*angles[key])
        ax.set(xlabel="Longitude (°E)",ylabel="Latitude (°N)",zticks=[])
        ax.tick_params(axis="both",which="major",labelsize=6.5,length=2,pad=-3)
        ax.set_xlabel("Longitude (°E)",fontsize=7.4,labelpad=-7)
        ax.set_ylabel("Latitude (°N)",fontsize=7.4,labelpad=-7)
        ax.set_xticks(np.arange(np.ceil(data.x.min()),data.x.max(),1))
        ax.set_yticks(np.arange(np.ceil(data.y.min()),data.y.max(),1))
        for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
            axis.set_pane_color((1,1,1,0))
            axis.line.set_color("#A9A9A9")
            axis.line.set_linewidth(.5)
        ax.text2D(.11,.91,caption,transform=ax.transAxes,fontsize=8.6,fontweight="bold")
    for col,bottom,cmap,norm in zip(["Rainfall","Runoff"],[.53,.13],[upper,lower],normalizers):
        bar=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),
                         cax=fig.add_axes([.915,bottom,.016,.25]))
        bar.set_label(col,fontsize=8.5)
        bar.ax.tick_params(labelsize=7.3,width=.65,length=2.5)
        bar.outline.set_linewidth(.55)


def enrichment_ring(ax,palette):
    n=42
    angle=np.pi/2-np.arange(n)*2*np.pi/n
    ring=np.c_[np.cos(angle),np.sin(angle)]
    colors=[palette[i//14] for i in range(n)]
    for i,c in enumerate(colors):
        theta=np.degrees(angle[i])
        ax.add_patch(Wedge((0,0),1.035,theta-3.95,theta+3.95,width=.055,
                          facecolor=c,edgecolor="white",lw=.15))
    for i in range(n):
        j=(i*5+9)%n
        if i==j:
            continue
        points=[ring[i]*.975,ring[i]*.22,ring[j]*.22,ring[j]*.975]
        path=MplPath(points,[MplPath.MOVETO,MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4])
        ax.add_patch(PathPatch(path,facecolor="none",edgecolor=colors[i],lw=1.5,alpha=.35))
    for i,title in enumerate(["Group A","Group B","Group C"]):
        position=ring[i*14+6]*1.24
        ax.text(*position,title,fontsize=8.5,ha="center",va="center",fontweight="bold")
    ax.set(xlim=(-1.46,1.46),ylim=(-1.23,1.29),aspect="equal")
    ax.set_axis_off()


def draw_network(ax,nodes,edges,colors,annotate):
    coords=nodes.set_index("node")[["x","y"]]
    valid=edges.source.isin(coords.index)&edges.target.isin(coords.index)
    chosen=edges.loc[valid]
    segments=np.stack([coords.loc[chosen.source].to_numpy(),coords.loc[chosen.target].to_numpy()],axis=1)
    ax.add_collection(LineCollection(segments,colors="#969696",
                      linewidths=.28+chosen.weight.to_numpy()*.45,alpha=.29))
    for category,d in nodes.groupby("category",sort=False):
        ax.scatter(d.x,d.y,s=47 if annotate else 17,c=colors[category],edgecolors="white",
                   linewidths=.34,alpha=.87,zorder=3)
    if annotate:
        for item in nodes.itertuples():
            if item.label:
                ax.annotate(item.label,(item.x,item.y),xytext=(6,4),textcoords="offset points",
                            fontsize=7.5,color=INK,zorder=4)
    ax.autoscale()
    ax.margins(.12)
    ax.set(aspect="equal")
    ax.set_axis_off()


def networks(fig,key,nodes,extras,profile):
    edges=extras["edges"]
    categories=list(nodes.category.drop_duplicates())
    colors=palette_for(profile,categories)
    if key=="106":
        ring=add_axes(fig,(.035,.05,.42,.89))
        sectors=list(colors.values())[:3]
        if len(sectors)<3:
            sectors=list(BASE[:3])
        enrichment_ring(ring,sectors)
        net=add_axes(fig,(.48,.04,.47,.91))
        draw_network(net,nodes,edges,colors,True)
        return
    groups=list(nodes.groupby("group",sort=False))
    if len(groups)!=2:
        raise ValueError("This layout requires exactly two sample groups.")
    for (group,table),left in zip(groups,[.10,.56]):
        ax=add_axes(fig,(left,.49,.34,.43))
        draw_network(ax,table,edges.loc[edges.group.eq(group)],colors,False)
        ax.set_title(group,fontsize=13.5,fontweight="bold",pad=2)
        scatter=add_axes(fig,(left,.11,.34,.28))
        xmin,xmax=0,max(1.,table.pi.max()+.03)
        ymin,ymax=min(-3.4,table.zi.min()-.2),max(3.,table.zi.max()+.2)
        scatter.axvspan(.62,xmax,color="#EBF1F4",zorder=0)
        scatter.axhline(2.5,color="#777777",ls="--",lw=.7)
        scatter.axvline(.62,color="#777777",ls="--",lw=.7)
        for category,d in table.groupby("category",sort=False):
            scatter.scatter(d.pi,d.zi,s=19,c=colors[category],alpha=.71,linewidths=0)
        scatter.set(xlim=(xmin,xmax),ylim=(ymin,ymax),
                    xlabel="Among-module connectivity (Pi)",ylabel="Within-module connectivity (Zi)")
        scatter.xaxis.label.set_size(8)
        scatter.yaxis.label.set_size(8)
        frame(scatter,True)


def radial_bars(fig,data,profile):
    ax=add_axes(fig,(.075,.08,.84,.84),projection="polar")
    sectors=list(data.sector.drop_duplicates())
    groups=list(data.group.drop_duplicates())
    colors=dict(zip(groups,["#5BA8CF","#88BBD5","#B5D4E6","#E0EFF6"]))
    colors.update({g:BASE[i%len(BASE)] for i,g in enumerate(groups) if g not in colors})
    cap=max((data.value+data.error).max(),.1)
    step=2*np.pi/len(sectors)
    bar_width=step*.713/len(groups)
    shade=["#F8E6E2","#FDFCDE","#E4F1F0","#EDE5F1","#E2EEFA","#F5E7D5"]
    for i,sector in enumerate(sectors):
        center=i*step
        ax.bar(center,cap*1.03,width=step*.894,bottom=.30*cap,
               color=shade[i%len(shade)],edgecolor="#C8C8C8",linewidth=.3)
        table=data.loc[data.sector.eq(sector)].set_index("group").reindex(groups)
        theta=center+(np.arange(len(groups))-(len(groups)-1)/2)*bar_width
        ax.bar(theta,table.value,width=bar_width*.88,bottom=.30*cap,align="center",
               color=[colors[g] for g in groups],edgecolor=INK,linewidth=.52,zorder=3)
        ax.errorbar(theta,table.value+.30*cap,yerr=table.error,
                    fmt="none",ecolor=INK,lw=.52,capsize=1.7,capthick=.52,zorder=4)
        ax.bar(center,cap*.040,width=step*.89,bottom=cap*1.465,
               color=shade[i%len(shade)],edgecolor=INK,linewidth=.4)
        ax.text(center,cap*1.39,sector,ha="center",va="center",fontsize=8.8,
                fontweight="bold",fontfamily=["Arial","DejaVu Sans"])
    ax.set(theta_offset=np.pi/2,theta_direction=-1,ylim=(0,cap*1.54),xticks=[],yticks=[])
    ax.spines["polar"].set_visible(False)
    handles=[Rectangle((0,0),1,1,facecolor=colors[g],edgecolor=INK,lw=.45,label=g) for g in groups]
    ax.legend(handles=handles,loc="upper right",bbox_to_anchor=(1.08,1.0),ncol=1,frameon=False,fontsize=9.5,
              handlelength=.92,handletextpad=.4,labelspacing=.3,borderaxespad=0)


def inward_profiles(fig,data,profile):
    ax=add_axes(fig,(.035,.055,.76,.885),projection="polar")
    sectors=list(data.sector.drop_duplicates())
    colors=palette_for(profile,sectors)
    gap=min(.032,1.5/len(sectors))
    step=(2*np.pi-gap*len(sectors))/len(data)
    cursor=0.
    levels=list(data.level.drop_duplicates())
    grays={v:plt.cm.Greys((i+1)/(len(levels)+1)) for i,v in enumerate(sorted(levels,key=str))}
    for sector,table in data.groupby("sector",sort=False):
        table=table.sort_values("position")
        t=cursor+(np.arange(len(table))+.5)*step
        width=len(table)*step
        middle=cursor+width/2
        ax.bar(middle,.59,width=width,bottom=.31,color="#FFFFFF",edgecolor="#5E5E5E",lw=.42)
        ax.bar(t,.066,width=step*1.01,bottom=.93,color=[grays[v] for v in table.level],lw=0)
        ax.bar(t,-.53*table.value.to_numpy(),width=step*1.018,bottom=.90,
               color=colors[sector],lw=0,alpha=.91)
        angle=np.degrees(middle)
        if 90<angle<270:
            angle+=180
        ax.text(middle,1.04,sector,rotation=angle-90,rotation_mode="anchor",
                ha="center",va="center",fontsize=7.3)
        cursor+=width+gap
    ax.set(theta_offset=np.pi/2,theta_direction=-1,ylim=(0,1.16),xticks=[],yticks=[])
    ax.spines["polar"].set_visible(False)
    handles=[Rectangle((0,0),1,1,facecolor=colors[name],label=name) for name in sectors]
    handles.extend(Rectangle((0,0),1,1,facecolor=color,label=f"Level {name}") for name,color in grays.items())
    ax.legend(handles=handles,loc="center left",bbox_to_anchor=(1.02,.5),fontsize=8.5,
              borderaxespad=0,handlelength=.9,handletextpad=.45,labelspacing=.19,frameon=False)


def lines_with_auc(fig,data,profile):
    overview=add_axes(fig,(.18,.12,.77,.79))
    groups=list(data.group.drop_duplicates())
    colors=palette_for(profile,groups)
    days=np.sort(data.day.unique())
    if len(days)<4:
        raise ValueError("Two iAUC insets require at least four time points.")
    mid=len(days)//2
    cut=days[mid]
    overview.axvspan(cut,days[-1]+np.diff(days).max()/2,facecolor="#F2F2F2",zorder=-1)
    overview.axvline(cut,color=INK,ls="--",lw=1.0)
    markers=["o","s","^","v","D"]
    max_y=0.
    for j,(group,d) in enumerate(data.groupby("group",sort=False)):
        stats=d.groupby("day").value.agg(["mean","sem"]).fillna(0)
        max_y=max(max_y,(stats["mean"]+stats["sem"]).max())
        overview.errorbar(stats.index,stats["mean"],yerr=stats["sem"],c=colors[group],
                          marker=markers[j%len(markers)],markersize=5.8,capsize=2.7,lw=2.6,
                          elinewidth=.94,label=group)
    overview.set(xlabel="Day",ylabel="Response",xticks=days,
                 ylim=(min(0,data.value.min()),max_y*1.58))
    overview.set_xlim(days[0],days[-1]+np.diff(days).max()/2)
    overview.legend(frameon=False,loc="lower left",bbox_to_anchor=(0,1.015),fontsize=9.4,
                    ncol=len(groups),handlelength=1.0,columnspacing=.78,handletextpad=.27)
    frame(overview)
    for left,time_points,title in zip([.23,.62],[days[:mid+1],days[mid:]],["iAUC: Exposure","iAUC: Cessation"]):
        ax=add_axes(fig,(left,.705,.29,.18))
        auc=[]
        for group in groups:
            subset=data.loc[data.group.eq(group)&data.day.isin(time_points)]
            values=[]
            for _,traj in subset.groupby("replicate"):
                traj=traj.groupby("day").value.mean().sort_index()
                if len(traj)==len(time_points):
                    y=traj.to_numpy()
                    values.append(np.sum(np.diff(traj.index.to_numpy())*(y[1:]+y[:-1]-2*y[0])/2))
            auc.append(np.asarray(values))
        if any(len(v)==0 for v in auc):
            raise ValueError("Each group needs a complete replicate in each iAUC period.")
        pos=np.arange(len(groups))
        means=[v.mean() for v in auc]
        se=[v.std(ddof=1)/np.sqrt(len(v)) if len(v)>1 else 0 for v in auc]
        ax.set_facecolor("none")
        ax.barh(pos,means,xerr=se,height=.63,color=[colors[g] for g in groups],
                edgecolor=INK,lw=.52,capsize=2.1,error_kw={"elinewidth":.65})
        for i,v in enumerate(auc):
            ax.scatter(v,i+np.linspace(-.20,.20,len(v)),s=7,c="#242424",linewidths=0,alpha=.49,zorder=4)
        ax.set(yticks=[],title=title)
        ax.title.set_size(10.6)
        ax.title.set_weight("bold")
        ax.tick_params(axis="x",labelsize=8.7)
        frame(ax)


DRAW = {
    **dict.fromkeys(("012","013","014","015"), zoom_plot),
    **dict.fromkeys(("058","059"), inset_volcano),
    **dict.fromkeys(("073","074"), labelled_umap),
    **dict.fromkeys(("102","103","104"), map_layers),
    **dict.fromkeys(("106","107"), networks),
    "119": lambda fig,key,data,profile: radial_bars(fig,data,profile),
    "126": lambda fig,key,data,profile: inward_profiles(fig,data,profile),
    "158": lambda fig,key,data,profile: lines_with_auc(fig,data,profile),
}


def render(fig,key,data,extras,profile):
    if key in {"058","059"}:
        DRAW[key](fig,key,data,extras["terms"])
    elif key in {"106","107"}:
        DRAW[key](fig,key,data,extras,profile)
    else:
        DRAW[key](fig,key,data,profile)
    make_type_readable(fig,key)


def make_type_readable(fig,key):
    scale={"012":1.50,"013":1.36,"014":1.03,"015":1.11,"058":1.34,"059":1.34,
           "073":1.40,"074":1.39,"106":1.14,"107":1.27,"119":1.08,"126":1.04,"158":1.13}
    factor=scale.get(key,1.)
    if key in {"102","103","104"}:
        return
    for ax in fig.axes:
        for label in (ax.xaxis.label,ax.yaxis.label):
            if label.get_text():
                label.set_fontsize(label.get_fontsize()*factor)
        for tick in ax.xaxis.get_ticklabels()+ax.yaxis.get_ticklabels():
            tick.set_fontsize(tick.get_fontsize()*factor)
            tick.set_fontweight("bold")
        for line in ax.spines.values():
            line.set_linewidth(max(line.get_linewidth(),.82))
        for label in ax.texts:
            if label.get_text():
                label.set_fontsize(label.get_fontsize()*min(factor,1.32))
