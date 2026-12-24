"""Case 007: pixel-aligned vertical raincloud with independent input data."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, mannwhitneyu

HERE=Path(__file__).resolve().parent
SPEC=json.loads((HERE/"原图规格.json").read_text(encoding="utf-8"))


def _read(path):
    source=Path(path)
    extension=source.suffixes[-2] if source.suffix.lower()==".gz" else source.suffix
    return pd.read_csv(source,sep="," if extension.lower()==".csv" else "\t",encoding="utf-8-sig")


def _baseline_range():
    positions=np.array(SPEC["tick_y_pixels"],dtype=float)
    ticks=np.array(SPEC["tick_y_values"],dtype=float)
    slope,intercept=np.polyfit(positions,ticks,1)
    _,top,_,bottom=SPEC["axes_px"]
    return (slope*bottom+intercept,slope*top+intercept),(slope,intercept)


def _figure(frame, *, order, ylabel, brackets=(), demo=False, point_cap=180, use_reference_widths=False):
    if frame.empty or not {"group","value"}.issubset(frame):
        raise ValueError("The input table needs group and value.")
    if len(set(order))!=len(order) or not 2<=len(order)<=4:
        raise ValueError("Case 007 supports two to four distinct groups.")
    if set(order)!=set(frame.group.dropna()):
        raise ValueError("The group order must list every group in the input exactly once.")
    if not isinstance(point_cap,int) or point_cap<1:
        raise ValueError("point_cap must be a positive integer.")
    if not np.isfinite(frame.value.to_numpy(dtype=float)).all():
        raise ValueError("Values must be finite.")
    canvas_width,canvas_height=SPEC["canvas_px"]
    left,top,right,bottom=SPEC["axes_px"]
    font=SPEC["font_pt_at_100_dpi"]
    colors=SPEC["palette"][:len(order)]
    x_left,x_right=SPEC["tick_x_px"][0],SPEC["tick_x_px"][-1]
    x=np.linspace(x_left,x_right,len(order))
    hinge=x+np.array(SPEC["hinge_x_px"][:len(order)])-np.array(SPEC["tick_x_px"][:len(order)])
    rng=np.random.default_rng(275)
    if demo:
        limits, (slope,intercept)=_baseline_range()
    else:
        spread=max(float(frame.value.max()-frame.value.min()),.03)
        limits=(frame.value.min()-.07*spread,frame.value.max()+(.11+.075*len(brackets))*spread)
    bins=[]
    peak=[]
    for name in order:
        v=frame.loc[frame.group.eq(name),"value"].to_numpy(dtype=float)
        if len(v)<2:
            raise ValueError(f"{name} requires at least two observations.")
        if np.ptp(v)==0:
            grid=np.array([v[0],v[0]])
            density=np.zeros(2)
        else:
            grid=np.linspace(v.min(),v.max(),380)
            density=gaussian_kde(v,bw_method="scott")(grid)
        bins.append((v,grid,density))
        peak.append(density.max())
    rc={"font.family":SPEC["font_family_approximation"],"pdf.fonttype":42,
        "axes.linewidth":.76,"figure.facecolor":"white","axes.facecolor":"white",
        "savefig.facecolor":"white"}
    with matplotlib.rc_context(rc):
        fig=plt.figure(figsize=(canvas_width/100,canvas_height/100),dpi=100)
        ax=fig.add_axes([left/canvas_width,(canvas_height-bottom)/canvas_height,
                         (right-left)/canvas_width,(bottom-top)/canvas_height])
        max_peak=max(peak)
        for i,(name,color,(values,grid,density)) in enumerate(zip(order,colors,bins)):
            if use_reference_widths and peak[i]:
                shade=SPEC["approximate_density_width_px"][i]*density/peak[i]
            elif max_peak:
                shade=min(48,right-hinge[i]-11)*density/max_peak
            else:
                shade=np.zeros_like(density)
            if peak[i]:
                ax.fill_betweenx(grid,hinge[i],hinge[i]+shade,color=color,edgecolor="none",zorder=1)
                ax.plot(hinge[i]+shade,grid,color="#363636",lw=1.3,zorder=2)
                ax.plot([hinge[i],hinge[i]],[grid[0],grid[-1]],color="#343434",lw=1.15,zorder=2)
            keep=rng.choice(values.size,min(values.size,point_cap),replace=False)
            offset=rng.uniform(-SPEC["scatter_strip_half_width_px"],SPEC["scatter_strip_half_width_px"],size=len(keep))
            size=(SPEC["scatter_diameter_px"]*.72)**2
            ax.scatter(x[i]+offset,values[keep],s=size,color=color,linewidths=0,alpha=.88,zorder=3)
            ax.boxplot(values,positions=[hinge[i]],widths=SPEC["box_width_px"],
                       patch_artist=True,manage_ticks=False,showfliers=False,
                       boxprops={"facecolor":"white","edgecolor":"#333333","linewidth":1.22},
                       medianprops={"color":"#262626","linewidth":2.2},
                       whiskerprops={"color":"#414141","linewidth":1.0},
                       capprops={"color":"#414141","linewidth":.95})
        ax.set(xlim=(left,right),ylim=limits,xticks=x,xticklabels=order)
        if len(order)==4:
            for tick in ax.get_xticklabels():
                tick.set(fontsize=font["x_tick"],fontweight="bold",fontstyle="italic" if demo else "normal")
        else:
            for tick in ax.get_xticklabels():tick.set(fontsize=font["x_tick"],fontweight="bold")
        if demo:
            ax.set_yticks(SPEC["tick_y_values"])
        else:
            ax.yaxis.set_major_locator(MaxNLocator(6))
        for tick in ax.get_yticklabels():
            tick.set(fontsize=font["y_tick"],fontweight="bold")
        ax.set_ylabel(ylabel,fontsize=font["y_label"],fontweight="bold")
        ax.yaxis.set_label_coords((21-left)/(right-left),.5)
        ax.yaxis.label.set_verticalalignment("center")
        ax.tick_params(axis="both",direction="out",width=1.05,length=3.05,pad=2.85)
        for spine in ax.spines.values():
            spine.set_color("#555555")
        by_name=dict(zip(order,x))
        for i,item in enumerate(brackets):
            name_a,name_b,p=item
            if name_a not in by_name or name_b not in by_name or not np.isfinite(p) or not 0<=p<=1:
                raise ValueError("Each annotation needs two displayed groups and a supplied P in [0, 1].")
            if demo:
                y=slope*SPEC["bracket_line_y_px"][i]+intercept
            else:
                y=limits[1]-(.062+i*.057)*(limits[1]-limits[0])
            a,b=sorted([by_name[name_a],by_name[name_b]])
            ax.hlines(y,a,b,color="#333333",lw=.76,zorder=5)
            ax.annotate(f"p = {p:.2g}",((a+b)/2,y),xytext=(0,3.0),
                        textcoords="offset points",ha="center",va="bottom",fontsize=font["p_annotation"])
        marker=SPEC["legend_marker_size_px"]
        legend_first=SPEC["legend_marker_top_px"]+(4-len(order))*12
        legend_labels=[]
        for i,(name,color) in enumerate(zip(order,colors)):
            py=legend_first+i*SPEC["legend_spacing_px"]
            r=Rectangle((SPEC["legend_marker_left_px"]/canvas_width,(canvas_height-py-marker)/canvas_height),
                        marker/canvas_width,marker/canvas_height,
                        facecolor=color,edgecolor="#353535",lw=1.0,transform=fig.transFigure)
            fig.add_artist(r)
            legend_labels.append(fig.text(
                SPEC["legend_label_left_px"]/canvas_width,(canvas_height-py-marker/2)/canvas_height,
                name,ha="left",va="center",fontsize=font["legend"],fontweight="bold",
                fontstyle="italic" if demo else "normal"))
        if demo:
            fig.text(.805,.672,"SIMULATED DATA",fontsize=8.4,color="#555555",ha="left",va="center")
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        longest=max(t.get_window_extent(renderer).width for t in legend_labels)
        room=canvas_width-SPEC["legend_label_left_px"]-5
        if longest>room:
            for label in legend_labels:
                label.set_fontsize(font["legend"]*room/longest)
        labels=ax.get_xticklabels()
        longest_x=max(t.get_window_extent(renderer).width for t in labels)
        if longest_x>min(np.diff(x))*.94:
            for label in labels:
                label.set_fontsize(font["x_tick"]*min(np.diff(x))*.94/longest_x)
        height=ax.yaxis.label.get_window_extent(renderer).height
        if height>bottom-top-12:
            ax.yaxis.label.set_fontsize(font["y_label"]*(bottom-top-12)/height)
    return fig


def _fixture():
    rng=np.random.default_rng(70)
    names=["subtilis","cereus","megaterium","circulans"]
    profiles=[
        ([3.6,7.5,10.5,11.8,13.9,16.6,19.4,22.8],175),
        ([3.8,5.3,7.35,9.62,12.85,15.9,17.7,18.75],182),
        ([2.0,3.65,5.15,6.0,6.95,8.3,9.9,14.80],186),
        ([.5,1.52,2.52,3.87,5.35,6.5,7.66,9.7],152),
    ]
    probs=[0,.08,.25,.50,.75,.89,.966,1]
    values={name:np.interp(rng.uniform(0,1,len_spec),probs,quantiles)
            for name,(quantiles,len_spec) in zip(names,profiles)}
    annotations=[(a,b,mannwhitneyu(values[a],values[b],alternative="two-sided").pvalue)
                 for a,b in zip(names[:-1],names[1:])]
    return pd.DataFrame([(k,v) for k,s in values.items() for v in s],columns=["group","value"]),names,annotations


def _save(fig, dest, dpi):
    dest=Path(dest)
    dest.parent.mkdir(parents=True,exist_ok=True)
    for suffix in ("png","pdf"):
        f=dest.parent/f"{dest.name}.{suffix}"
        fig.savefig(f,dpi=dpi,facecolor="white")
    plt.close(fig)
    print(dest)
