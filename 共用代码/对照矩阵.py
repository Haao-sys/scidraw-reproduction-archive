"""Matrix, triangular heatmap, and bubble-grid variants from the reference catalog."""
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.path import Path as MarkerPath
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, linkage

from 对照基础 import INK, axis, color_map, grouped, hue, in_frame, order, palette, tag


def matrix(data):
    if {"row","column","value"}.issubset(data):
        frame=data.pivot_table(index="row",columns="column",values="value",aggfunc="mean",sort=False)
        return frame.reindex(index=order(data.row),columns=order(data.column))
    frame=data.select_dtypes(include=np.number)
    if frame.shape[1]<2:
        raise ValueError("Supply row, column and value or a numeric matrix with two columns.")
    return frame.corr()


def colorbar(fig,img,coords,label="",horizontal=False):
    cax=fig.add_axes(coords)
    cb=fig.colorbar(img,cax=cax,orientation="horizontal" if horizontal else "vertical")
    if label:
        cb.set_label(label,fontsize=8)
    cb.ax.tick_params(labelsize=7,width=.57,length=2)
    cb.outline.set_linewidth(.55)


def tick_grid(ax,rows,cols,*,stride_x=1,stride_y=1,top=False,fontsize=6.5):
    ax.set(xticks=np.arange(len(cols))[::stride_x],xticklabels=cols[::stride_x],
           yticks=np.arange(len(rows))[::stride_y],yticklabels=rows[::stride_y])
    ax.tick_params(labelsize=fontsize,width=.5,length=2,pad=2,
                   labeltop=top,top=top,labelbottom=not top,bottom=not top)
    for t in ax.get_xticklabels():
        t.set_rotation(60)
        t.set_ha("left" if top else "right")


def grid_axes(ax,rows,cols,stroke="#D8DBE0"):
    ax.set_xticks(np.arange(-.5,len(cols),1),minor=True)
    ax.set_yticks(np.arange(-.5,len(rows),1),minor=True)
    ax.grid(which="minor",color=stroke,lw=.36)
    ax.tick_params(which="minor",length=0)


def cluster(ax,link,orientation="top"):
    if link is None:
        ax.set_axis_off()
        return []
    dd=dendrogram(link,orientation=orientation,ax=ax,no_labels=True,link_color_func=lambda _: "#5E666E")
    for line in ax.collections:
        line.set_linewidth(.6)
    ax.set_axis_off()
    return dd["leaves"]


def heat(fig,profile,data,extras):
    code=profile["case"]
    m=matrix(data)
    arr=m.to_numpy(dtype=float)
    rows=list(m.index)
    cols=list(m.columns)
    if not np.isfinite(arr).any():
        raise ValueError("The heatmap contains no numeric values.")
    redblue=color_map(["#356692","#98C1DA","#FFFFFF","#E7A399","#AB363B"])
    topological=color_map(["#267A3A","#92D15D","#E4F4C0","#FCE48F","#DE332D"])
    if code in {"020","023","024"} and min(arr.shape)>2:
        heat_clustered(fig,code,m,redblue)
        return
    if code in {"045","046","048"}:
        heat_panels(fig,code,data,m)
        return
    if code=="170":
        heat_table(fig,m)
        return
    rect={"018":(.32,.13,.51,.69),"019":(.30,.13,.50,.71),
          "021":(.22,.14,.71,.70),"022":(.21,.14,.72,.67),
          "025":(.125,.221,.785,.57),"026":(.125,.221,.785,.57),
          "047":(.20,.13,.675,.70)}.get(code,(.18,.17,.68,.67))
    ax=fig.add_axes(rect)
    square=arr.shape[0]==arr.shape[1]
    stride_x=max(1,len(cols)//32)
    stride_y=max(1,len(rows)//41)
    bar=None
    if code in {"021","022"} and square:
        m2=matrix(extras.get("second",data)).reindex(index=rows,columns=cols)
        base=np.nan_to_num(arr)
        alt=np.nan_to_num(m2.to_numpy())
        i,j=np.indices(arr.shape)
        selections=[(i>=j,base,"#BD3C42","#1E6198" if code=="021" else "#723F98"),
                    (i<j,alt,"#BD3C42","#67AA53" if code=="022" else "#1E6198")]
        for keep,table,lo,hi in selections:
            cmap=color_map([lo,"#FFFFFF",hi])
            scatter=ax.scatter(j[keep],i[keep],c=table[keep],s=np.clip(abs(table[keep])*28,2,28),
                              cmap=cmap,vmin=-1,vmax=1,marker="o" if code=="022" else "s",linewidths=0)
            if bar is None:
                bar=scatter
        ax.set(xlim=(-.5,len(cols)-.5),ylim=(len(rows)-.5,-.5))
        grid_axes(ax,rows,cols,"#E6E8EB")
        track=np.arange(len(cols)).reshape(1,-1)//max(1,len(cols)//6)
        cm=color_map(["#59A8AB","#D69C62","#AE73AA","#6898C0","#84AF58","#BB5869"])
        rail=fig.add_axes((rect[0],rect[1]+rect[3]+.008,rect[2],.012))
        rail.imshow(track,aspect="auto",cmap=cm)
        rail.set_axis_off()
        side=fig.add_axes((rect[0]-.025,rect[1],.012,rect[3]))
        side.imshow(track.T,aspect="auto",cmap=cm)
        side.set_axis_off()
    elif code=="047" and square:
        a=arr.copy()
        ii,jj=np.indices(a.shape)
        lower=np.ma.masked_where(ii+jj<=a.shape[0]-1,a)
        upper=np.ma.masked_where(ii+jj>=a.shape[0]-1,a)
        lim=max(1,np.nanquantile(abs(a),.97))
        upper_cm=color_map(["#100808","#792121","#DF4319","#F4C74A"])
        lower_cm=color_map(["#0A071A","#2B2866","#4845AD","#70A8EB","#6CCE72"])
        top=ax.imshow(upper,cmap=upper_cm,vmin=0,vmax=lim,interpolation="nearest",aspect="auto")
        below=ax.imshow(lower,cmap=lower_cm,vmin=0,vmax=lim,interpolation="nearest",aspect="auto")
        colorbar(fig,top,(.90,.53,.018,.23),"Active")
        colorbar(fig,below,(.90,.22,.018,.23),"Repressed")
    else:
        a=arr.copy()
        if code in {"018","019"} and square:
            a=np.ma.masked_where(np.triu(np.ones(a.shape,dtype=bool),1),a)
        cmap=topological if code in {"025","026"} else redblue
        vmin,vmax=(-1,1.45) if code in {"025","026"} else (-1,1)
        if code=="018":
            cmap=color_map(["#27252D","#B8B7BA","#FFFFFF","#F1A36B","#A3040D"])
        bar=ax.imshow(a,cmap=cmap,interpolation="bilinear" if code=="025" else "nearest",
                      aspect="auto",vmin=vmin,vmax=vmax)
        if len(rows)<55:
            grid_axes(ax,rows,cols)
        if code in {"025","026"}:
            b=ax.twinx()
            b.plot(np.arange(len(cols)),np.nanmean(arr,axis=0),color="#3975A5",lw=.9,
                   marker="o",markersize=1.5,zorder=6)
            b.axhline(0,color="#77869D",ls="--",lw=.61)
            b.set_ylabel("Mean effect",fontsize=8)
            b.tick_params(labelsize=7)
            ax.set_ylabel("Mutation",fontsize=9)
        if code=="018":
            side=fig.add_axes((rect[0]+rect[2]+.004,rect[1],.014,rect[3]))
            side.imshow(np.arange(len(rows)).reshape(-1,1)//max(1,len(rows)//6),aspect="auto",cmap="tab20")
            side.set_axis_off()
            head=fig.add_axes((rect[0],rect[1]+rect[3]+.048,rect[2],.081))
            score=np.nanmean(abs(arr),axis=0)
            c=[palette(profile,6)[j*6//len(cols)] for j in range(len(cols))]
            head.bar(np.arange(len(cols)),score,color=c,width=.7,lw=0)
            head.set_axis_off()
        if code=="019":
            b=fig.add_axes((.81,rect[1],.105,rect[3]),sharey=ax)
            magnitudes=np.nanmean(np.abs(arr),axis=1)
            c=[("#715086","#48937F","#986B91")[i*3//len(rows)] for i in range(len(rows))]
            b.barh(range(len(rows)),magnitudes,color=c,height=.72)
            b.set(yticks=[])
            axis(b,small=True)
    axis(ax,full=code not in {"018","019"},small=True)
    tick_grid(ax,rows,cols,stride_x=stride_x,stride_y=stride_y,
              top=code in {"018","019","021","022","047"},fontsize=5.6 if max(arr.shape)>30 else 6.7)
    if bar is not None:
        if code in {"025","026"}:
            colorbar(fig,bar,(.135,.835,.77,.027),"Mutation effect",True)
        else:
            colorbar(fig,bar,(.30,.055,.43,.016),"Correlation",True)


def heat_clustered(fig,code,m,redblue):
    rows=list(m.index)
    cols=list(m.columns)
    arr=m.to_numpy()
    clean=np.nan_to_num(arr,nan=0.)
    zr=linkage(clean,method="average")
    zc=linkage(clean.T,method="average")
    if code=="023":
        d=fig.add_axes((.202,.82,.64,.11))
        leaves=cluster(d,zr)
        a=arr[np.ix_(leaves,leaves)]
        data=np.ma.masked_where(np.triu(np.ones(a.shape,dtype=bool),1),a)
        ax=fig.add_axes((.07,.13,.87,.675))
        trans=Affine2D().rotate_deg(-45).scale(1,-1)+ax.transData
        lim=a.shape[0]
        img=ax.imshow(data,extent=(0,lim,lim,0),origin="upper",cmap=redblue,vmin=-1,vmax=1,transform=trans)
        ax.set(xlim=(0,lim*1.45),ylim=(-lim*.74,lim*.055),aspect="auto")
        ax.set_axis_off()
        for k,j in enumerate(leaves[::max(1,lim//25)]):
            i=k*max(1,lim//25)
            ax.text(.707*i-.21,-.707*i-.5,rows[j],rotation=312,ha="right",va="top",fontsize=5.8)
            ax.text(.707*(i+lim)+.24,-.707*(lim-i)-.53,rows[j],rotation=47,ha="left",va="top",fontsize=5.8)
        colorbar(fig,img,(.91,.26,.015,.33),"Correlation")
        return
    ax=fig.add_axes((.23,.17,.57,.64))
    c=fig.add_axes((.23,.818,.57,.13))
    r=fig.add_axes((.23,.033,.57,.091) if code=="020" else (.118,.17,.10,.64))
    ii=cluster(r,zr,"bottom" if code=="020" else "left")
    jj=cluster(c,zc)
    a=arr[np.ix_(ii,jj)]
    if code=="020" and a.shape[0]==a.shape[1]:
        cmap2=color_map(["#6B5781","#ECE1D4","#D37941","#B73346"])
        indx=np.eye(len(a),dtype=bool)
        ax.imshow(np.ma.masked_where(np.tril(np.ones(a.shape,dtype=bool)),a),cmap=redblue,vmin=-1,vmax=1,aspect="auto")
        bar=ax.imshow(np.ma.masked_where(np.triu(np.ones(a.shape,dtype=bool)) | indx,a),cmap=cmap2,vmin=-1,vmax=1,aspect="auto")
    else:
        bar=ax.imshow(a,cmap=color_map(["#6A9691","#FFFFFF","#C080A6"]),
                      vmin=-.7,vmax=.7,aspect="auto",interpolation="nearest")
        grid_axes(ax,ii,jj)
        side=fig.add_axes((.211,.17,.012,.64))
        side.imshow(np.arange(len(ii)).reshape(-1,1)//6,aspect="auto",cmap="tab20")
        side.set_axis_off()
    tick_grid(ax,[rows[p] for p in ii],[cols[p] for p in jj],stride_x=max(1,len(jj)//27),
              stride_y=max(1,len(ii)//34),fontsize=6.3)
    ax.tick_params(labelleft=False,labelright=True,left=False,right=True,labelbottom=code!="020")
    axis(ax,full=True,small=True)
    colorbar(fig,bar,(.905,.34,.016,.37),"Value")


def heat_panels(fig,code,data,m):
    arr=m.to_numpy()
    names=list(m.index)
    columns=list(m.columns)
    marks=None
    if "mark" in data:
        marks=data.pivot_table(index="row",columns="column",values="mark",aggfunc="first",sort=False).reindex(index=names,columns=columns)
    if code=="048":
        n=min(3,len(columns))
        groups=np.array_split(np.arange(len(columns)),n)
        bands=np.array_split(np.arange(len(names)),2)
        axes=in_frame(fig,n*2,columns=n,area=(.14,.26,.86,.88),gap=(.033,.19))
        for k,ax in enumerate(axes):
            i,j=divmod(k,n)
            x,y=groups[j],bands[i]
            if len(y)==0:
                ax.set_axis_off()
                continue
            cm=color_map(["#15101A","#3F2F93","#74ACDB"]) if i else color_map(["#140A0A","#A72C21","#F28826","#FCE16B"])
            h=ax.imshow(arr[np.ix_(y,x)],cmap=cm,aspect="auto",vmin=0,vmax=1.3)
            tick_grid(ax,[names[xi] for xi in y],[columns[xj] for xj in x],stride_x=2,fontsize=5.6)
            ax.tick_params(labelbottom=i==1,labelleft=j==0)
            tag(ax,f"Set {j+1} / row group {i+1}", "#D5CDD1",size=6.7)
            if i==1:
                rail=ax.inset_axes([0,-.099,1,.055])
                rail.imshow((np.arange(len(x))//3).reshape(1,-1),cmap="tab20",aspect="auto")
                rail.set_axis_off()
            if j==n-1:
                colorbar(fig,h,(.89,.30+i*.35,.015,.175),"Value")
        return
    split=max(1,len(names)//7)
    indices=[np.arange(len(names))]
    if code=="046" and len(names)>3:
        indices=[np.arange(split),np.arange(split,len(names))]
    cmap=color_map(["#56A8B6","#FFFFFF","#CE775D"])
    for i,idx in enumerate(indices):
        rr=(.34,.16,.48,.67) if len(indices)==1 else ((.34,.765,.48,.11) if not i else (.34,.158,.48,.554))
        ax=fig.add_axes(rr)
        vals=arr[idx]
        tickrows=[names[j] for j in idx]
        if code=="045" and len(idx)>4:
            vals=np.insert(vals,split,np.nan,axis=0)
            tickrows.insert(split,"")
        im=ax.imshow(vals,cmap=cmap,vmin=-.65,vmax=.65,aspect="auto")
        axis(ax,full=True,small=True)
        grid_axes(ax,tickrows,columns)
        tick_grid(ax,tickrows,columns,fontsize=6.6)
        if i==0 and len(indices)>1:
            ax.tick_params(labelbottom=False,bottom=False)
        if marks is not None:
            for j,k in zip(*np.nonzero(np.isfinite(vals)&(np.abs(vals)>.35))):
                rr=tickrows[j]
                if rr in marks.index:
                    txt=marks.loc[rr,columns[k]]
                    if pd.notna(txt) and str(txt):
                        ax.text(k,j,str(txt),ha="center",va="center",fontsize=6.4,color=INK)
    colorbar(fig,im,(.36,.921,.44,.017),"Fold change",True)


def heat_table(fig,m):
    arr=m.to_numpy()
    n,p=arr.shape
    ax=fig.add_axes((.17,.18,.76,.67))
    cmaps=[color_map(["#F8FCFE","#A4C4DF","#386A9B"]),
           color_map(["#F0F9ED","#9EC88A","#459B63"]),
           color_map(["#FFF2E0","#EDB376","#D75A34"]),
           color_map(["#EEEEEE","#BFBFBF","#666666"])]
    vals=arr[np.isfinite(arr)]
    lo,hi=np.quantile(vals,[.01,.99])
    for i in range(n):
        for j in range(p):
            value=arr[i,j]
            if not np.isfinite(value):
                continue
            color=cmaps[min(3,j*4//p)](np.clip((value-lo)/max(hi-lo,1e-9),0,1))
            ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=color,edgecolor="#72777F",lw=.36))
            if p<=25 and n<=40:
                ax.text(j,i,f"{value:.0f}" if abs(value)>2 else f"{value:.1f}",ha="center",va="center",fontsize=6.4,
                        color="white" if np.dot(color[:3],[.21,.72,.07])<.46 else INK)
    ax.set(xlim=(-.5,p-.5),ylim=(n-.5,-.5))
    tick_grid(ax,list(m.index),list(m.columns),top=True,fontsize=7.0)
    axis(ax,full=True,small=True)
    for j,label in enumerate(["RNA rank","Simulation rank","Usability","Scalability"]):
        x=.19+j*.183
        fig.text(x,.10,label,fontsize=7.8,fontweight="bold")
        rail=fig.add_axes((x,.058,.144,.020))
        rail.imshow(np.arange(6).reshape(1,-1),aspect="auto",cmap=cmaps[j])
        rail.set_axis_off()


def dots(fig,profile,data):
    code=profile["case"]
    if code=="171" and {"site","category","value"}.issubset(data):
        from structures import spatial_pies
        return spatial_pies(data,facet=True)
    if not {"feature","column","fraction","value"}.issubset(data):
        raise ValueError("Supply feature, column, fraction and value.")
    names=order(data.feature)
    columns=order(data.column)
    if code in {"061","171"}:
        panels=grouped(data,"module")
        if code=="171" and len(panels)==1:
            panels=[("",data)]
    elif code=="027" and len(columns)>2:
        halves=np.array_split(columns,2)
        panels=[(label,data.loc[data.column.isin(sub)]) for label,sub in zip(["Group A","Group B"],halves)]
    else:
        panels=[("",data)]
    area=(.24,.23,.86,.908) if code in {"060","061"} else (.16,.22,.84,.89)
    if code=="143":
        area=(.49,.18,.81,.91)
    if code=="171":
        area=(.10,.185,.89,.88)
    axes=in_frame(fig,len(panels),columns=2 if code=="027" else 1,area=area,gap=(.031,.055))
    cmap=color_map(["#F3FAEF","#B0CD9E","#529163","#226A43"]) if code in {"060","061"} else color_map(["#285E80","#B0CDD8","#FFFDF8","#D9775C"])
    if code in {"143","144","171"}:
        cmap=color_map(["#437D9D","#62A475","#D0B85A","#C8756B","#8C548D"])
    norm=Normalize(np.nanquantile(data.value,.02),np.nanquantile(data.value,.98),clip=True)
    for i,((label,part),ax) in enumerate(zip(panels,axes)):
        cols=order(part.column)
        rows=names if code=="027" else order(part.feature)
        xm={v:j for j,v in enumerate(cols)}
        ym={v:j for j,v in enumerate(rows)}
        ypos=part.feature.map(ym).to_numpy(dtype=float)
        if code in {"027","060"} and "module" in part:
            groups=order(part.module)
            offsets={k:i*.58 for i,k in enumerate(groups)}
            ypos=ypos+part.module.map(offsets).to_numpy()
            ytick=np.arange(len(rows),dtype=float)
            for group,piece in part.groupby("module",sort=False):
                take=[ym[name] for name in order(piece.feature)]
                ytick[take]+=offsets[group]
                span=(min(take)+offsets[group]-.4,max(take)+offsets[group]+.42)
                ax.axhspan(*span,facecolor="#F5F6F7" if group in groups[::2] else "white",zorder=0)
                if code=="027" and i==0:
                    ax.text(-.13,np.mean(span),str(group),transform=ax.get_yaxis_transform(),
                            ha="right",va="center",fontsize=6.5)
        else:
            ytick=np.arange(len(rows),dtype=float)
        v=part.fraction.to_numpy(dtype=float)
        sizes=np.clip(v,0,1)*(67 if code in {"028","144"} else 37 if code in {"060","061"} else 51)+4
        fractions=[c for c in part.columns if str(c).startswith("part_")]
        if code=="171" and fractions:
            colors=palette(profile,len(fractions),["#5B9D56","#A361AA","#6B92BB"])
            for row,(xx,yy,ss) in enumerate(zip(part.column.map(xm),ypos,sizes)):
                components=part.iloc[row][fractions].to_numpy(dtype=float)
                if not np.isfinite(components).all() or (components<0).any() or components.sum()<=0:
                    continue
                angles=np.r_[0,np.cumsum(components)/components.sum()*2*np.pi]
                for start,stop,c in zip(angles[:-1],angles[1:],colors):
                    if stop<=start:
                        continue
                    arc=np.linspace(start,stop,21)
                    coords=np.vstack(([0,0],np.c_[np.cos(arc),np.sin(arc)],[0,0]))
                    marker=MarkerPath(coords)
                    ax.scatter(xx,yy,s=ss*1.66+5,color=c,marker=marker,edgecolor="#72757A",
                               linewidths=.32,alpha=.87,zorder=3)
        else:
            ax.scatter(part.column.map(xm),ypos,s=sizes,c=part.value,cmap=cmap,norm=norm,
                       lw=.62 if code=="028" else .35,edgecolors="#474C50" if code in {"027","028","060","061"} else "#64686F",
                       alpha=.87,zorder=3,rasterized=True)
        ax.set(xlim=(-.53,len(cols)-.47),ylim=(max(ytick)+.58,-.62),xticks=np.arange(len(cols)),
               xticklabels=[str(c) for c in cols],yticks=ytick,yticklabels=[str(r) for r in rows])
        ax.tick_params(axis="x",labelrotation=57,labelbottom=i==len(panels)-1 or code=="027")
        if i and code=="027":
            ax.tick_params(labelleft=False,left=False)
        if code in {"061","027","171"}:
            tag(ax,label,"#E2E3E5",size=7.6)
        if code=="171":
            ax.grid(color="#D5D9DC",lw=.43)
            ax.tick_params(axis="x",labelsize=4.3)
        else:
            axis(ax,full=True,small=True)
    if code=="143":
        left=fig.add_axes((.16,.18,.278,.73))
        vals=data.groupby("feature",sort=False).value.mean().reindex(names)
        med=np.argsort(vals.to_numpy())
        left.scatter(vals.to_numpy()[med],np.arange(len(med)),s=13,c="#353C46",lw=0)
        left.axvline(0,color="#C8CED5",lw=.7)
        left.set(yticks=np.arange(len(med)),yticklabels=np.asarray(names)[med],ylim=(len(med)-.4,-.55),xlabel="Signature")
        axis(left,full=True,small=True,grid=True)
        side=fig.add_axes((.852,.18,.095,.73))
        side.barh(np.arange(len(med)),abs(vals.to_numpy()),color=np.where(vals>=0,"#D58B5A","#87AFBF"),height=.72)
        side.set(ylim=(len(med)-.4,-.55),yticks=[],xlabel="Distance")
        axis(side,small=True,grid=True)
    elif code=="171" and any(str(c).startswith("part_") for c in data.columns):
        fractions=[c for c in data if str(c).startswith("part_")]
        fig.legend(handles=[Rectangle((0,0),1,1,color=c,label=str(f)) for f,c in zip(fractions,palette(profile,len(fractions),["#5B9D56","#A361AA","#6B92BB"]))],
                   loc="upper right",bbox_to_anchor=(.985,.915),frameon=False,fontsize=7.2,handlelength=.8)
    else:
        colorbar(fig,ScalarMappable(norm=norm,cmap=cmap),(.90,.54,.017,.26),"Value")
        handles=[Line2D([],[],ls="none",marker="o",markersize=3+sz*5,mec="#555A5E",mfc="white",
                        label=f"{sz:.0%}") for sz in [.25,.50,.75,1.]]
        fig.legend(handles=handles,loc="lower right",bbox_to_anchor=(.99,.22),fontsize=6.8,
                   title="Fraction",title_fontsize=7,frameon=False,handletextpad=.4)
