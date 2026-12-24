"""Shared geometry and style for the supplied ZBTB10 figure reconstruction."""
from pathlib import Path
import matplotlib as mpl
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent
W, H = 1376.0, 1787.012987
WIDTH_MM = 183.0
HEIGHT_MM = WIDTH_MM * H / W
PT = WIDTH_MM / 25.4 * 72 / W
TEAL = '#4C938F'
PURPLE = '#7363AC'
GOLD = '#E6C383'
LAVENDER = '#CFD0E5'
MINT = '#B4CFCA'
ORANGE = '#E68131'
INK = '#111111'

def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'font.size': 22*PT, 'axes.labelsize': 24*PT, 'axes.titlesize': 22*PT,
        'xtick.labelsize': 21*PT, 'ytick.labelsize': 21*PT,
        'axes.linewidth': .65, 'axes.edgecolor': INK, 'text.color': INK,
        'xtick.color': INK, 'ytick.color': INK,
        'xtick.major.width': .6, 'ytick.major.width': .6,
        'xtick.major.size': 4, 'ytick.major.size': 4,
        'axes.spines.right': False, 'axes.spines.top': False,
        'legend.frameon': False, 'legend.fontsize': 21*PT,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'figure.facecolor': 'white', 'savefig.facecolor': 'white',
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'axes.unicode_minus': True,
    })

def bounds(x,y,w,h):
    return [x/W,1-(y+h)/H,w/W,h/H]

def axes(fig,x,y,w,h,name=None,off=False):
    ax=fig.add_axes(bounds(x,y,w,h), label=name)
    if off: ax.set_axis_off()
    return ax

def text(fig,x,y,value,size=22,ha='left',va='center',**kw):
    return fig.text(x/W,1-y/H,value,fontsize=size*PT,ha=ha,va=va,**kw)

def panel(fig,letter,x,y):
    return text(fig,x,y,letter,size=32,fontweight='bold',va='top')

def simple_axis(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(direction='out', pad=2)
    ax.grid(False)

def legend(fig,x,y,items,size=22,dy=26,marker_px=16):
    for j,(label,col) in enumerate(items):
        fig.add_artist(Line2D([x/W],[1-(y+j*dy)/H],transform=fig.transFigure,
                             marker='o',markersize=marker_px*PT,
                             markerfacecolor=col,markeredgecolor=INK,
                             markeredgewidth=.65,linestyle='none'))
        text(fig,x+22,y+j*dy,label,size=size)
