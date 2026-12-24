"""Common drawing primitives for the case-specific reference layouts."""
import re

from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from scipy.ndimage import gaussian_filter1d


INK = "#30343b"
GROUPS = ("#527DA1","#C66E57","#5E9379","#887CAC","#CFAB5C","#4FA5AF","#967D63",
          "#B16A8F","#6B8D52","#5F628D","#448CBD","#B78457")
SOURCE_COLORS = re.compile(r"#[0-9A-Fa-f]{8}(?![0-9A-Fa-f])|#[0-9A-Fa-f]{6}(?![0-9A-Fa-f])")


def palette(profile, count, choices=None):
    raw = SOURCE_COLORS.findall(profile.get("colors",""))
    raw = [item[:7] for item in raw]
    if choices is None:
        choices=[p for p in raw if p.upper() not in {"#FFFFFF","#000000"}]
    colors = list(dict.fromkeys([*choices,*GROUPS]))
    return [colors[i % len(colors)] for i in range(count)]


def color_map(colors,name="reference"):
    return LinearSegmentedColormap.from_list(name,colors)


def order(series):
    return list(series.dropna().drop_duplicates())


def grouped(data, field):
    if field not in data:
        return [("",data)]
    result=list(data.groupby(field,sort=False,dropna=False))
    if not result:
        return [("",data)]
    return result


def in_frame(fig, n, *, columns=0, area=(.09,.14,.95,.92), gap=(.05,.10)):
    if n<1:
        raise ValueError("At least one panel is required.")
    columns=min(n,columns or (2 if n>1 else 1))
    rows=(n+columns-1)//columns
    left,bottom,right,top=area
    sx,sy=gap
    # Compress spacing when a source layout has many panels.
    sx=min(sx,(right-left)*.33/max(1,columns-1))
    sy=min(sy,(top-bottom)*.38/max(1,rows-1))
    w=(right-left-(columns-1)*sx)/columns
    h=(top-bottom-(rows-1)*sy)/rows
    return [fig.add_axes((left+(i%columns)*(w+sx), top-h-(i//columns)*(h+sy),w,h))
            for i in range(n)]


def axis(ax, *, full=False, small=False, grid=False):
    ax.spines[["top","right"]].set_visible(full)
    for spine in ax.spines.values():
        spine.set_color("#5A5C60")
        spine.set_linewidth(.67)
    ax.tick_params(labelsize=7.7 if small else 9.1,width=.65,length=2.5,pad=2.2)
    if grid:
        ax.set_axisbelow(True)
        ax.grid(color="#DADEE3",lw=.44,alpha=.75)


def tag(ax,text,fill="#E3E6EB",size=8.1):
    ax.add_patch(Rectangle((0,1),1,.115,transform=ax.transAxes,color=fill,
                           ec="#616773",linewidth=.55,clip_on=False))
    ax.text(.5,1.056,str(text),transform=ax.transAxes,ha="center",va="center",
            fontsize=size,fontweight="bold",clip_on=False)


def simple_legend(ax,names,colors,*,location="best",size=7.8,columns=1):
    handles=[Line2D([],[],marker="o",markersize=5,lw=0,color=c,label=str(n))
             for n,c in zip(names,colors)]
    if handles:
        ax.legend(handles=handles,loc=location,frameon=False,fontsize=size,ncol=columns,
                  handlelength=.8,columnspacing=.8,handletextpad=.5,labelspacing=.36)


def density_1d(values,lim=None):
    values=np.asarray(values,dtype=float)
    values=values[np.isfinite(values)]
    if len(values)<2:
        return np.array([]),np.array([])
    a,b=(values.min(),values.max()) if lim is None else lim
    if b<=a:
        a-=.1
        b+=.1
    diff=(b-a)*.08
    freq,edges=np.histogram(values,bins=122,range=(a-diff,b+diff),density=False)
    smooth=gaussian_filter1d(freq.astype(float),2.6)
    return (edges[:-1]+edges[1:])/2,smooth/max(smooth.max(),1e-12)


def hue(c,alpha):
    return to_rgba(c,alpha)


def shape_map(names):
    markers=("o","s","^","D","v","P","X","p")
    return {item:markers[i%len(markers)] for i,item in enumerate(names)}



def readable(fig):
    """Strengthen text on ordinary axes while preserving space for dense reference grids."""
    panels=[ax for ax in fig.axes if ax.axison and ax.get_label()!="<colorbar>"]
    for ax in panels:
        if ax.get_position().width<.092 or ax.get_position().height<.085:
            continue
        for label in [ax.xaxis.label,ax.yaxis.label]:
            if label.get_text():
                label.set_fontsize(max(label.get_fontsize(),10.3))
                label.set_fontweight("bold")
        if ax.title.get_text():
            ax.title.set_fontsize(max(ax.title.get_fontsize(),9.1))
            ax.title.set_fontweight("bold")
        for dim in [ax.xaxis,ax.yaxis]:
            ticks=[tick for tick in dim.get_ticklabels() if tick.get_visible() and tick.get_text().strip()]
            if len(ticks)>12 or max((len(tick.get_text()) for tick in ticks),default=0)>18:
                continue
            floor=8.8 if len(panels)>4 else 9.3
            for tick in ticks:
                tick.set_fontsize(max(tick.get_fontsize(),floor))
                if re.fullmatch(r"[−+\-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[−+\-]?\d+)?",tick.get_text(),re.I):
                    tick.set_fontweight("semibold")
        legend=ax.get_legend()
        if legend:
            for item in legend.get_texts():
                item.set_fontsize(max(item.get_fontsize(),8.2))
