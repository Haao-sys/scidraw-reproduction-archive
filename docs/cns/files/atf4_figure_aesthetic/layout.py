"""Shared fixed-canvas typography and geometry for the reference aesthetic."""
from pathlib import Path
import matplotlib as mpl
from matplotlib.patches import Rectangle
BASE = Path(__file__).resolve().parent
W = 1408.
H = W * 2710 / 2134
WIDTH_MM = 183.
HEIGHT_MM = WIDTH_MM * H / W
PT = (WIDTH_MM / 25.4 * 72) / W
CORAL = '#F8766D'
TEAL = '#00BFC4'
INK = '#333333'
CELL_TYPES = ['RG1','RG2','RG3','RG4','RG5','RG6','Ext1','Ext2','Int1','Int2','Int3','Neuroblast1','Neuroblast2','Neuron','Other1','Other2','Pericyte','Mesenchyme','Microglia','Blood']
CONTROL = r'$Atf4^{fl/fl}$'
MUTANT = r'$Emx1$–Cre;$Atf4^{fl/fl}$'

def style():
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
      'font.size':13*PT,'axes.labelsize':13*PT,'axes.titlesize':13*PT,
      'xtick.labelsize':12.5*PT,'ytick.labelsize':12.5*PT,
      'axes.linewidth':.55,'axes.edgecolor':'#666666','xtick.color':'#666666','ytick.color':'#666666',
      'xtick.major.width':.45,'ytick.major.width':.45,'xtick.major.size':2,'ytick.major.size':2,
      'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
      'figure.facecolor':'white','savefig.facecolor':'white','axes.unicode_minus':True,
      'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold'})

def bounds(x,y,w,h):
    return [x/W,1-(y+h)/H,w/W,h/H]

def axes(fig,x,y,w,h,name=None,off=False):
    ax=fig.add_axes(bounds(x,y,w,h),label=name)
    if off: ax.set_axis_off()
    return ax

def text(fig,x,y,value,size=13,ha='left',va='center',**kw):
    return fig.text(x/W,1-y/H,value,fontsize=size*PT,ha=ha,va=va,**kw)

def panel(fig,letter,x,y):
    # Keep the bold panel marker inside the page box; the reference includes a
    # small white margin above each marker.
    return text(fig,x,y+4,letter,size=23,fontweight='bold',va='top',color='black')

def simple_axis(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(direction='out',pad=1.5)
    ax.grid(False)

def group_legend(fig,x,y,size=13,dy=18):
    for j,(label,col) in enumerate([(CONTROL,CORAL),(MUTANT,TEAL)]):
        fig.add_artist(Rectangle((x/W,1-(y+j*dy+5)/H),10/W,10/H,
                       transform=fig.transFigure,facecolor=col,edgecolor='none'))
        text(fig,x+15,y+j*dy,label,size=size)
