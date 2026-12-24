"""Shared coordinates and typography for the A–G reference reconstruction."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = Path(__file__).resolve().parent
W, H = 1632., 1535.
WIDTH_MM = 183.
HEIGHT_MM = WIDTH_MM * 1882 / 2000
PT = WIDTH_MM / 25.4 * 72 / W
WT, HET, RED = '#C3D8E8', '#66ADD2', '#E8343E'

def rect(x,y,w,h):
    return [x/W,1-(y+h)/H,w/W,h/H]

def axes(fig,box,name='',**kwargs):
    ax=fig.add_axes(rect(*box),**kwargs)
    ax.set_label(name)
    return ax

def text(fig,x,y,s,size=22,**kwargs):
    opts=dict(fontsize=size*PT,ha='left',va='center',color='#222222')
    opts.update(kwargs)
    return fig.text(x/W,1-y/H,s,**opts)

def panel(fig,letter,x,y):
    return text(fig,x,y,letter,40,fontweight='bold',va='top')

def canvas_axis(fig,box,name=''):
    ax=axes(fig,box,name)
    ax.set_xlim(box[0],box[0]+box[2]);ax.set_ylim(box[1]+box[3],box[1]);ax.axis('off')
    return ax

def swatch(fig,x,y,color,label,size=21,width=14):
    fig.add_artist(Rectangle((x/W,1-(y+width/2)/H),width/W,width/H,
        transform=fig.transFigure,facecolor=color,edgecolor='#454545',linewidth=.45))
    return text(fig,x+width+4,y,label,size)

def style():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
      'font.size':20*PT,'axes.titlesize':24*PT,'axes.labelsize':20*PT,
      'text.color':'#222222','axes.edgecolor':'#444444','axes.labelcolor':'#222222',
      'xtick.color':'#333333','ytick.color':'#333333','axes.linewidth':.6,
      'xtick.major.size':2.1,'ytick.major.size':2.1,'xtick.major.width':.5,'ytick.major.width':.5,
      'xtick.major.pad':2,'ytick.major.pad':2,'axes.spines.top':False,'axes.spines.right':False,
      'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white',
      'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,
      'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic',
      'mathtext.bf':'Arial:bold','legend.frameon':False})
