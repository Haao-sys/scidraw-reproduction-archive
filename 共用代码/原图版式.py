"""Original-layout variants drawn from the SciDraw reference and tutorial settings."""
from math import ceil

from matplotlib import colormaps
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle, Wedge
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


RADAR = {"001", "002", "003", "004"}
VOLCANO = {"052", "053", "054"}
CASES = RADAR | VOLCANO
LAYOUT_NOTES = {
    "001": "单面板五轴多边形，红蓝两层。沿用原图的虚线外框、内外数值位置和右侧图例。",
    "002": "四列排十个六轴多边形分面，每个面板有独立颜色和数值标注。",
    "003": "一行五个圆形分面，按组绘制彩色条带，并在右边放组别说明。",
    "004": "三组八轴圆形分面，按参考图画双色外圈。",
    "052": "左侧总图，右侧九个分面。使用 log₂FC 横轴、调整后 P 值纵轴和双色阈值底色。",
    "053": "九个细胞群横排，横轴为调整后 P 值的负对数，纵轴为 log₂FC，保留上下调标记。",
    "054": "八个组沿纵向排列，以 log₂FC 为横轴，并用中间色块和蓝红散点区分比较与方向。",
}
CLUSTERS = ["B", "CD14+ Mono", "CD8 T", "DC", "FCGR3A+ Mono", "Memory CD4 T", "Naive CD4 T", "NK", "Platelet"]
RADAR_002 = ["Alaska Range", "Southwest Greenland", "Scandinavian Mountains",
             "Pamir and Tien Shan", "Ecuadorian Andes", "European Alps", "Himalayas",
             "Chilean Andes", "Caucasus Mountains", "Southern Alps"]
RADAR_003 = ["MC1", "MC2", "MC3", "MC4", "MC5"]
RADAR_003_LABELS = ["healthy", "low HDL-C", "high LDL-C", "obesity-related mixed", "hyperglycemia"]
RADAR_004 = ["PG3:High", "PG2:Low", "PG1:Low"]
SET_052 = ["#a8c4d2", "#afd1ae", "#a596c1", "#edbe9b", "#99b3c2", "#e5af9f", "#c5c58d", "#ded098", "#d7756e"]
SET_053 = ["#c0322f", "#26aee7", "#96ca39", "#51aa44", "#f7bcd0", "#f1bd58", "#68c2b2", "#f74141", "#b783b6"]


def inputs(code):
    rng = np.random.default_rng(np.random.SeedSequence([498, int(code)]))
    if code == "001":
        labels = ["Optical refractive index (at 450 nm)", "Electrical resistance\n(Ω)",
                  "Young’s modulus\n(GPa)", "Mechanical hardness\n(GPa)", "Thermal conductivity\n"+r"$\mathrm{W}\,\mathrm{m}^{-1}\,\mathrm{K}^{-1}$"]
        points = {
            "Sample A": ([.89, .59, .32, .55, .64], [2.33, 6.1e9, 345, 52, 1450]),
            "Sample B": ([1., 1., 1., 1., 1.], [2.48, 9.5e15, 1040, 93, 2050]),
        }
        return pd.DataFrame([(axis, group, v, "Comparison", shown) for group, (values, display) in points.items()
                             for axis, v, shown in zip(labels, values, display)],
                            columns=["axis", "group", "value", "facet", "display"]), {}
    if code in RADAR:
        names = {"002": RADAR_002, "003": RADAR_003, "004": RADAR_004}[code]
        axes = (list("ABCDEFGH") if code == "004" else list("ABCDEF") if code == "002"
                else ["BMI", "LDL-C", "HDL-C", "TC", "TG", "ApoA", "ApoB", "GLU",
                      "ALT", "AST", "LPA", "CRP", "WBC", "RBC", "HGB", "PLT", "BUN", "UA"])
        records = []
        for i, name in enumerate(names):
            if code == "003":
                vals = np.clip(rng.gamma(1.5, .11, len(axes)) + .04, .04, .88)
                vals[(i * 4 + 2) % len(vals)] = .44 + i*.075
            elif code == "004":
                vals = [[.69,.98,.19,.13,.12,.11,.91,.92],
                        [.93,.71,.98,.64,.76,.53,.28,.36],
                        [.41,.34,.92,.90,.82,.80,.29,.43]][i]
            else:
                vals = np.clip(rng.beta(2.3, 1.7, len(axes)), .24, .98)
            scales = [4, 250, 12, 90, 7, 125]
            for j, (axis, value) in enumerate(zip(axes, vals)):
                display = round(value*scales[j % len(scales)], 1) if code == "002" else value
                records.append((axis, name, value, name, display))
        return pd.DataFrame(records, columns=["axis", "group", "value", "facet", "display"]), {}
    panels = CLUSTERS
    if code == "054":
        panels = ["Malignant vs Benign", "Stage II vs I", "Stage III vs I", "Stage III vs II",
                  "Stage IV vs I", "Stage IV vs II", "Stage IV vs III", "N+ vs N0"]
    records = []
    for j, name in enumerate(panels):
        count = 540 if code == "054" else 250
        if code == "052":
            count = 96 if j==len(panels)-1 else 32
        if code == "052":
            left = rng.uniform(-3.9,-.53,count//2)
            right = rng.uniform(.53,3.9,count//2)
            effect = np.r_[left,right]
            if j < len(panels)-1:
                effect = rng.choice([-1,1],count)*(.55+rng.gamma(1.3,.39,count))
            score = rng.uniform(1.32,4.9,count)
        else:
            sigma = 1.17 if code == "054" else 1.28 + .16*j
            effect = np.clip(rng.normal(j*.045,sigma,count),-4.9,7.8) if code == "054" else rng.normal(0,sigma,count)
            if code == "053":
                score = np.clip(10+rng.gamma(1.1,10,count)*(1.+np.abs(effect)*.77),0,290)
            else:
                score = rng.uniform(1.4,8.,count)
        top = set(np.argsort(effect)[:5]) | set(np.argsort(effect)[-5:])
        records.extend((name,x,10.**(-p),f"G{j+1}{i:03d}" if i in top else "")
                       for i,(x,p) in enumerate(zip(effect,score)))
    frame = pd.DataFrame(records,columns=["panel","effect","q","label"])
    return frame, {}


def ordered(series):
    return list(series.drop_duplicates())


def wrap(values):
    return np.r_[values, values[0]]


def radar_points(ax, data, labels, colors, *, circle, grid, markers=False):
    angle = np.pi/2 - np.arange(len(labels))*2*np.pi/len(labels)
    x,y = np.cos(angle),np.sin(angle)
    for r in grid:
        if circle:
            ax.add_patch(Circle((0,0),r,fill=False,edgecolor="#A9ADB0" if r<1 else "#6C7175",lw=.65))
        else:
            ax.plot(r*wrap(x),r*wrap(y),color="#B6B9BC",ls="--" if len(grid)==1 else "-",lw=.60)
    for vx,vy in zip(x,y):
        ax.plot([0,vx],[0,vy],color="#BCBFC1",linestyle="--" if len(grid)==1 else "-",lw=.58,zorder=0)
    for (group,values),color in zip(data.groupby("group",sort=False),colors):
        values = values.set_index("axis").reindex(labels)
        radii = values.value.to_numpy(dtype=float)
        xx, yy = x*radii,y*radii
        if np.isfinite(radii).all():
            ax.fill(wrap(xx),wrap(yy),facecolor=to_rgba(color,.38),edgecolor="none")
            ax.plot(wrap(xx),wrap(yy),color=color,ls="--" if len(grid)==1 else "-",lw=1.06)
        if markers or not np.isfinite(radii).all():
            ax.scatter(xx,yy,s=10 if markers else 16,color=color,linewidths=0,zorder=3)
    return x,y


def number_label(value):
    try:
        value=float(value)
    except (ValueError,TypeError):
        return str(value)
    if abs(value)>=1e5:
        mantissa, exponent=f"{value:.1e}".split("e")
        return rf"${float(mantissa):g}\times10^{{{int(exponent)}}}$"
    if abs(value)>=1000:
        return f"{value:,.0f}"
    return f"{value:g}"



def base_radar(fig,data,code):
    labels = ordered(data.axis)
    groups = ordered(data.group)
    pal = ["#096DF5","#E41A1C","#416B53","#775193"]
    axes = fig.add_axes((.079,.062,.83,.87), xlim=(-1.56,2.04), ylim=(-1.40,1.33), aspect="equal")
    axes.set_axis_off()
    colors = [pal[i % len(pal)] for i in range(len(groups))]
    x,y=radar_points(axes,data,labels,colors,circle=False,grid=[1])
    if len(groups)==2:
        outer = data.loc[data.group.eq(groups[1])].set_index("axis").reindex(labels).value.to_numpy(float)
        axes.plot(wrap(x*outer),wrap(y*outer),color="#171717",lw=1.12,ls="--")
    five_axes = len(labels)==5
    label_positions = [(0,1.24),(1.42,.61),(1.05,-1.04),(-1.08,-1.04),(-1.36,.61)]
    outer_values = [(0,1.10),(1.23,.27),(.87,-.87),(-.85,-.87),(-1.14,.27)]
    for i,(label,vx,vy) in enumerate(zip(labels,x,y)):
        if five_axes:
            position=label_positions[i]
            alignment="top" if i in {2,3} else "center"
        else:
            position=(1.35*vx,1.15*vy)
            alignment="center"
        axes.text(*position,label,fontsize=12.4,ha="center",va=alignment)
    if "display" in data:
        for j, (_, group) in enumerate(data.groupby("group",sort=False)):
            values = group.set_index("axis").reindex(labels)
            for i,(vx,vy,row) in enumerate(zip(x,y,values.itertuples())):
                if pd.isna(row.display) or not np.isfinite(row.value):
                    continue
                radius=abs(row.value)*(.80 if j==0 else 1.13)
                position=outer_values[i] if j==1 and five_axes else (vx*radius,vy*radius)
                axes.text(*position,number_label(row.display),ha="center",va="center",
                          color="white" if j==0 else "#222222",fontsize=10.7,zorder=5)
    handles = [Patch(facecolor=to_rgba(c,.35),edgecolor="none",label=str(group)) for group,c in zip(groups,colors)]
    axes.legend(handles=handles,loc="center left",bbox_to_anchor=(.73,.29),frameon=False,
                borderpad=0,handlelength=1.,labelspacing=.35,fontsize=11)


def radar_facets(fig,data,code):
    facets = list(data.groupby("facet",sort=False))
    labels = ordered(data.axis)
    palettes = {
        "002": ["#2E2A2B", "#2F509E", "#A8C873", "#E5614C", "#82581F", "#CF4E9C", "#97A1A7", "#3EBCB6", "#8C57A2", "#DC9445"],
        "003": ["#559D3C", "#3977AE", "#ED8431", "#D1362B", "#624094"],
        "004": ["#F49F66", "#8BCEE5", "#25AB60"],
    }
    slots = {"002":4,"003":5,"004":3}[code]
    ncols=min(slots,len(facets))
    nrows=ceil(len(facets)/ncols)
    left,bottom,right,top={"002":(.075,.04,.91,.95),
                           "003":(.028,.19,.76,.87),
                           "004":(.09,.13,.93,.88)}[code]
    cell_x=(right-left)/ncols
    cell_y=(top-bottom)/nrows
    for i, (name,frame) in enumerate(facets):
        color=palettes[code][i % len(palettes[code])]
        left_i=left+(i % ncols)*cell_x
        bottom_i=top-(i//ncols+1)*cell_y
        rect=(left_i+.009,bottom_i+.008,cell_x-.018,cell_y-.016)
        ax = fig.add_axes(rect, aspect="equal", xlim=(-1.27,1.27), ylim=(-1.26,1.24))
        ax.set_axis_off()
        if code=="004":
            ax.add_patch(Wedge((0,0),1.19,-57,123,width=.19,fc="#cde8ef",ec="none"))
            ax.add_patch(Wedge((0,0),1.19,123,303,width=.19,fc="#e7e5e8",ec="none"))
        colors=[color if j==0 else palettes[code][(i+j)%len(palettes[code])] for j,_ in enumerate(ordered(frame.group))]
        x,y=radar_points(ax,frame,labels,colors,circle=code!="002",
                         grid=[.26,.52,.76,1.],markers=code!="002")
        if code=="002":
            fig.text(left_i+cell_x/2,bottom_i+cell_y*.93,str(name),fontsize=6.9,fontweight="bold",ha="center")
            if "display" in frame and frame.group.nunique()==1:
                values=frame.set_index("axis").reindex(labels)
                for vx,vy,item in zip(x,y,values.itertuples()):
                    if np.isfinite(item.value) and pd.notna(item.display):
                        radius=min(1.08,item.value+.12)
                        ax.text(vx*radius,vy*radius,f"{item.display:g}",color="#424242",ha="center",va="center",fontsize=6.5)
        elif code=="003":
            for label,vx,vy in zip(labels,x,y):
                ax.text(vx*1.04,vy*1.04,str(label),color="#4B4B4B",ha="center",va="center",fontsize=6.0)
            fig.add_artist(Rectangle((left_i+.005,bottom_i),cell_x-.009,cell_y*.84,
                                     edgecolor="#52575B",lw=.55,fill=False))
            fig.add_artist(Rectangle((left_i+.005,bottom_i+cell_y*.84),cell_x-.009,cell_y*.13,
                                     facecolor=to_rgba(color,.47),edgecolor="#52575B",lw=.7))
            fig.text(left_i+cell_x*.5,bottom_i+cell_y*.902,str(name),ha="center",va="center",
                     fontsize=10,fontweight="bold")
            if nrows==1:
                suffix=RADAR_003_LABELS[i] if str(name) in RADAR_003 else ""
                fig.text(.77,.74-i*.117,f"{name}: {suffix}".rstrip(": "),color=color,fontsize=8.5,va="center")
        else:
            for label,vx,vy in zip(labels,x,y):
                ax.text(vx*1.08,vy*1.08,str(label),ha="center",va="center",fontsize=10.5)
            fig.text(left_i+cell_x*.5,bottom_i+cell_y*.9,str(name),ha="center",va="center",fontsize=11)



def axis_style(ax, fontsize=8.5):
    ax.tick_params(width=.6, length=2.3, labelsize=fontsize, pad=2.6)
    for spine in ax.spines.values():
        spine.set_linewidth(.70)
        spine.set_color("#696969")


def strip(ax, text, color, *, white=False, height=.098):
    ax.add_patch(Rectangle((0,1),1,height,transform=ax.transAxes,facecolor=color,
                           edgecolor="#8E9397",lw=.60,clip_on=False))
    ax.text(.5,1+height*.48,str(text),ha="center",va="center",transform=ax.transAxes,
            color="#FFFFFF" if white else "#252525",fontsize=7.9,fontweight="bold",clip_on=False)


def volatility(data):
    if not {"panel","effect","q"}.issubset(data):
        raise ValueError("The data table needs panel, effect and q.")
    data = data.copy()
    q = pd.to_numeric(data.q,errors="coerce")
    keep = q.between(0,1,inclusive="right") & np.isfinite(data.effect)
    data = data.loc[keep].assign(score=-np.log10(q[keep]))
    if data.empty:
        raise ValueError("At least one finite effect and adjusted P value in (0, 1] is required.")
    return data


def grouped_volcano(fig,data):
    groups=list(data.groupby("panel",sort=False))
    colors = {name:SET_052[i%len(SET_052)] for i,(name,_) in enumerate(groups)}
    effects=data.effect.to_numpy()
    max_effect=max(4.3,np.abs(effects).max()+.18)
    ymin=min(1.18,data.score.min()-.1)
    ymax=max(5.08,data.score.max()+.14)

    def draw(ax, points, sizes):
        ax.axvspan(-max_effect, -.5, color="#C7DFE8", zorder=0)
        ax.axvspan(.5, max_effect, color="#FFD8DF", zorder=0)
        ax.scatter(points.effect,points.score,s=sizes,c=points.panel.map(colors),
                   alpha=.92,lw=0,rasterized=True)
        ax.set(xlim=(-max_effect,max_effect),ylim=(ymin,ymax))
        axis_style(ax)

    main=fig.add_axes((.092,.16,.439,.74))
    draw(main,data,21)
    main.set(xlabel=r"$\log_2(\mathrm{FC})$",ylabel=r"$-\log_{10}(\mathrm{adjusted}\ P)$")
    main.set_xticks([-4,-2,-.5,.5,2,4])
    main.yaxis.set_major_locator(MaxNLocator(4))
    ncols=min(len(groups),3)
    nrows=ceil(len(groups)/ncols)
    for i,(name,points) in enumerate(groups):
        w,h=.43/ncols,.78/nrows
        row,col=divmod(i,ncols)
        cell=fig.add_axes((.55+col*w,.16+(nrows-row-1)*h,w-.010,h-.052))
        draw(cell,points,9.5)
        strip(cell,name,colors[name],white=True,height=.22)
        cell.set_xticks([-4,4])
        cell.set_yticks([1.3,2.8,4.3])
        if col:
            cell.tick_params(axis="y",labelleft=False,left=False)
        if row<nrows-1:
            cell.tick_params(axis="x",labelbottom=False,bottom=False)
    fig.text(.76,.034,r"$\log_2(\mathrm{FC})$",ha="center",fontsize=9.8)


def horizontal_facets(fig,data):
    groups=list(data.groupby("panel",sort=False))
    n=len(groups)
    if n>12:
        raise ValueError("Use at most 12 panels for the one-row SciDraw layout.")
    extent = max(1.,-data.effect.min(),data.effect.max())*1.115
    end = max(1.,data.score.max()*1.10)
    gap=.006
    step=.887/n
    for i,(name,part) in enumerate(groups):
        ax=fig.add_axes((.079+i*step,.23,step-gap,.62))
        ax.scatter(part.score,part.effect,s=5,c="#B9B9B9",alpha=.70,linewidths=0,rasterized=True)
        ax.axhline(0,color="#8E8E8E",ls=(0,(1.2,2.1)),lw=1,zorder=0)
        color=SET_053[i%len(SET_053)]
        if "label" in part:
            selected=part.loc[part.label.fillna("").astype(str).ne("")].copy()
        else:
            selected=part.iloc[0:0].copy()
            selected["label"]=""
        selected["abs_effect"]=selected.effect.abs()
        selected=selected.nlargest(8,"abs_effect")
        ax.scatter(selected.score,selected.effect,s=7,c=color,linewidths=0,zorder=3)
        for j,row in enumerate(selected.itertuples()):
            right=row.score<end*.51
            ax.annotate(str(row.label),(row.score,row.effect),xytext=(2 if right else -2,(j%3)-1),
                        textcoords="offset points",ha="left" if right else "right",va="center",
                        color=color,fontsize=5.9,clip_on=True)
        ax.set(xlim=(0,end),ylim=(-extent,extent))
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.yaxis.set_major_locator(MaxNLocator(7))
        axis_style(ax,7.2)
        ax.tick_params(axis="x",rotation=39)
        if i:
            ax.tick_params(axis="y",labelleft=False,left=False)
        strip(ax,name,"#D8DADB")
    fig.text(.51,.057,r"$-\log_{10}(\mathrm{adjusted}\ P)$",ha="center",fontsize=10.5)
    fig.text(.026,.53,r"$\log_2(\mathrm{FC})$",ha="center",va="center",rotation=90,fontsize=10.5)


def stacked_volcano(fig,data):
    groups=list(data.groupby("panel",sort=False))
    top=len(groups)
    xmin=min(-4.75,data.effect.min()-.25)
    xmax=max(7.7,data.effect.max()+.25)
    ax=fig.add_axes((.163,.135,.707,.744))
    rng=np.random.default_rng(154)
    scale=np.linspace(.10,.87,top)
    blue,red="#0099CC","#CC3333"
    cmap=colormaps["RdBu"]
    for i,(name,part) in enumerate(groups):
        ax.axhspan(i-.455,i+.455,color="#F1F2F3" if i%2 else "#E9ECEE",lw=0,zorder=0)
        score=part.score.to_numpy()
        score = score / max(1., score.max())
        jitter=rng.uniform(-.34,.34,len(part))*(.42+.58*score)
        effect=part.effect.to_numpy()
        minus=effect<-.66
        plus=effect>.66
        ax.scatter(effect[minus],i+jitter[minus],s=6,c=blue,alpha=.68,linewidths=0,rasterized=True,zorder=2)
        ax.scatter(effect[plus],i+jitter[plus],s=6,c=red,alpha=.68,linewidths=0,rasterized=True,zorder=2)
        ax.add_patch(Rectangle((-.27,i-.445),.54,.89,fc=cmap(scale[i]),ec="#737C81",lw=.5,zorder=3))
        ax.text(0,i,str(name),ha="center",va="center",fontsize=8.3,zorder=5,
                bbox={"boxstyle":"round,pad=.16","fc":"white","ec":"#62676A","lw":.45})
        if "label" in part:
            selected=part.loc[part.label.fillna("").astype(str).ne("")].copy()
            selected["abs_effect"]=selected.effect.abs()
            for j,row in enumerate(selected.nlargest(4,"abs_effect").itertuples()):
                shift = .14 + .12*(j % 2)
                ax.annotate(str(row.label),(row.effect,i+shift if j%3 else i-shift),
                            ha="left" if row.effect>0 else "right",va="center",
                            fontsize=7.3,fontstyle="italic",color="#29343A",clip_on=True)
    handles = [Line2D([],[],linestyle="",marker="o",markersize=5,color=c,label=label)
               for c,label in [(blue,"Significant Down"),(red,"Significant Up")]]
    ax.set(xlim=(xmin,xmax),ylim=(-.55,top-.43),yticks=[],xlabel="Log2 Fold Change",ylabel="Group")
    ax.legend(handles=handles,loc="lower right",bbox_to_anchor=(1,1.02),ncol=2,
              frameon=False,fontsize=8.4,columnspacing=.9,handletextpad=.3)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    axis_style(ax,9.5)
    ax.spines[["top","right","left"]].set_visible(False)


def draw(fig,code,data):
    if code in RADAR:
        required={"axis","group","value"}
        if not required.issubset(data) or data.empty:
            raise ValueError("Radar input needs axis, group and value.")
        data=data.copy()
        if "facet" not in data:
            data["facet"]="Comparison" if code=="001" else data.group
        if code=="001":
            data=data.loc[data.facet.eq(data.facet.iloc[0])]
        if data.duplicated(["facet","group","axis"]).any():
            raise ValueError("Radar values must be unique by facet, group and axis.")
        data["value"]=pd.to_numeric(data.value,errors="raise")
        low,high=data.value.min(),data.value.max()
        if low<0 or high>1:
            data["value"]=(data.value-min(0,low))/max(high-min(0,low),1e-12)
        (base_radar if code=="001" else radar_facets)(fig,data,code)
    else:
        renderer={"052":grouped_volcano,"053":horizontal_facets,"054":stacked_volcano}[code]
        renderer(fig,volatility(data))
