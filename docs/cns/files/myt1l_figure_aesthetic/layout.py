"""Shared reference-layout coordinates, colors and editable type."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = Path(__file__).resolve().parent
W, H = 1629., 1536.
WIDTH_MM = 183.
HEIGHT_MM = WIDTH_MM * 1885 / 2000
PT = WIDTH_MM / 25.4 * 72 / W
BLUE = ['#C6DAEC', '#6AACD6', '#04539C']
CYCLE = ['#5679BA', '#FAE84D', '#F48070']

def rect(x,y,w,h):
    return [x/W, 1-(y+h)/H, w/W, h/H]

def text(fig,x,y,s,size=22,**kw):
    opts = dict(fontsize=size*PT, ha='left', va='center', color='#252525')
    opts.update(kw)
    return fig.text(x/W,1-y/H,s,**opts)

def axes(fig,box,name='',**kw):
    ax=fig.add_axes(rect(*box),**kw)
    ax.set_label(name)
    return ax

def canvas_axis(fig,box,name=''):
    ax=axes(fig,box,name)
    ax.set_xlim(box[0],box[0]+box[2]); ax.set_ylim(box[1]+box[3],box[1])
    ax.axis('off')
    return ax

def style():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
      'font.size':21*PT,'axes.titlesize':26*PT,'axes.labelsize':19*PT,
      'text.color':'#252525','axes.edgecolor':'#444444','axes.labelcolor':'#252525',
      'xtick.color':'#333333','ytick.color':'#333333','axes.linewidth':.6,
      'xtick.major.size':2.1,'ytick.major.size':2.1,'xtick.major.width':.5,'ytick.major.width':.5,
      'xtick.major.pad':1.8,'ytick.major.pad':1.8,'axes.spines.top':False,'axes.spines.right':False,
      'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white',
      'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,
      'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic',
      'mathtext.bf':'Arial:bold','legend.frameon':False})

def panel(fig,letter,x,y):
    return text(fig,x,y,letter,39,fontweight='bold',va='top')

def swatch(fig,x,y,color,label,size=19,width=13):
    fig.add_artist(Rectangle((x/W,1-(y+width/2)/H),width/W,width/H,
        transform=fig.transFigure,facecolor=color,edgecolor='#555555',linewidth=.4))
    return text(fig,x+width+4,y,label,size)
