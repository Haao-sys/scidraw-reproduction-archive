"""Compact, reference-aligned layout. All geometry is in a 938 x 752 grid.

Values come from reference_data.py and are synthetic design examples.
Small p/q labels are transcriptions of the reference for placement study;
they are never computed from the demonstration data.
"""
from pathlib import Path
import json
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
import matplotlib as mpl
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, to_rgba
import numpy as np
import pandas as pd

from reference_data import d_box_data, g_box_data, e_composition_data, f_embedding_data, h_index_data, F_PALETTE

ROOT = Path(__file__).resolve().parent
W, H = 938., 752.
SIZE = (183 / 25.4, 183 / 25.4 * H / W)
LOGICAL_DPI = W / SIZE[0]
PX_TO_PT = 72 / LOGICAL_DPI
TREATMENTS = ['Nab-PTX', 'Nab-PTX + ATZ', 'PTX + ATZ', 'PTX']
BANDS = ['#C4DFE0', '#EEE0B8', '#D9CDD9', '#9FC793']
LINEAGE = {'T cells': '#E69E53', 'B cells': '#AD4050', 'NK cells': '#99AC67', 'Myeloid': '#2B9297'}
D_TOP = ['#ADCDDA', '#729FB9', '#99CFD2', '#409CA2']
D_BOTTOM = ['#D5A0AC', '#C46F81', '#EDCB97', '#D39C53']
G_COLORS = ['#ADCBD8', '#739EB7', '#EACA9B', '#D4A15B', '#CEB6C7', '#A87C9C', '#BAD4A9', '#8DB678']
G_LABELS = ['Nab-PTX.R.Pre', 'Nab-PTX.R.Post', 'Nab-PTX+ATZ.R.Pre', 'Nab-PTX+ATZ.R.Post',
            'PTX+ATZ.R.Pre', 'PTX+ATZ.R.Post', 'PTX.R.Pre', 'PTX.R.Post']
CELL_COLORS = {
    'Myeloid': '#85AABC', 'CD56+ NK': '#E4CADC', 'pDC': '#B6B5BF', 'Mast': '#565181',
    'CD4+ T': '#DECCC2', 'CD16+ NK': '#E2D49C', 'Plasma': '#AB1F6A', 'CD20+ B': '#AEC268',
    'Bfoc': '#A87DA2', 'CD8+ T': '#97C9B6',
}
CLUSTER_COLORS = {
    'CD4+ T cell': '#EE8178', 'CD8+ T cell': '#7AC9AD', 'CD56+ NK cell': '#D6DD9F',
    'CD16+ NK cell': '#EEE09B', 'pDC': '#C5C0C3', 'CD20+ B cell': '#96BF62',
    'Follicular B cell': '#B381B3', 'Plasma cell': '#D31B7C', 'Myeloid cell': '#85AABF',
    'Mast cell': '#61518A',
}
CLUSTER_COLORS = {name.replace(' T cell', '+ T cell').replace(' NK cell', '+ NK cell').replace(' B cell', '+ B cell') if name.startswith('CD') else name:color for name,color in F_PALETTE.items()}


def apply_style():
    mpl.rcParams.update({
        'font.size': 5.7, 'axes.labelsize': 5.8, 'axes.titlesize': 5.8,
        'xtick.labelsize': 5.4, 'ytick.labelsize': 5.3, 'axes.linewidth': .58,
        'xtick.major.width': .43, 'ytick.major.width': .43,
        'xtick.major.size': 1.8, 'ytick.major.size': 1.8,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.fontset': 'custom',
        'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'figure.facecolor': 'white', 'savefig.facecolor': 'white',
        'legend.frameon': False, 'axes.unicode_minus': False,
    })


def bounds(x, y, w, h):
    return [x / W, 1 - (y + h) / H, w / W, h / H]


def axes(fig, x, y, w, h, name=None, off=False):
    ax = fig.add_axes(bounds(x, y, w, h), label=name)
    if off:
        ax.set_axis_off()
    return ax


def label(fig, x, y, text, size=10., ha='left', va='center', color='#171717', **kwargs):
    # size is the height scale of reference-grid text; convert to points.
    return fig.text(x / W, 1 - y / H, text, fontsize=size * PX_TO_PT,
                    ha=ha, va=va, color=color, **kwargs)


def panel(fig, name, x, y):
    label(fig, x, y, name, size=18.8, fontweight='bold')


def band(fig, x, y, w, h, title, color):
    fig.add_artist(Rectangle((x / W, 1 - (y + h) / H), w / W, h / H,
                            transform=fig.transFigure, facecolor=color,
                            linewidth=0, clip_on=False))
    label(fig, x + w / 2, y + h / 2 + .5, title, size=10.3, ha='center')


def style_axis(ax, full=False):
    for side, spine in ax.spines.items():
        spine.set_visible(full or side in ['left', 'bottom'])
        spine.set_linewidth(.58)
        spine.set_color('#242424')
    ax.tick_params(direction='out', width=.43, length=1.7, pad=1.2)
    ax.grid(False)


def superscript(text):
    return text.replace('+ T', r'$^{+}$ T').replace('+ NK', r'$^{+}$ NK').replace('+ B', r'$^{+}$ B')


def scatter_box(ax, data, colors, seed, width=.61):
    """Light quartile boxes, colored medians, sparse jitter and natural fliers."""
    rng = np.random.default_rng(seed)
    bp = ax.boxplot(data, positions=np.arange(len(data)), widths=width, patch_artist=True,
                    whis=1.5, showfliers=False, manage_ticks=False)
    for i, (color, box) in enumerate(zip(colors, bp['boxes'])):
        box.set_facecolor(to_rgba(color, .63))
        box.set_edgecolor(to_rgba(color, .93))
        box.set_linewidth(.6)
        bp['medians'][i].set(color=color, linewidth=.75)
        for whisker in bp['whiskers'][2 * i:2 * i + 2]:
            whisker.set(color=color, linewidth=.56, alpha=.77)
        for cap in bp['caps'][2 * i:2 * i + 2]:
            cap.set(color=color, linewidth=.54, alpha=.8)
        ax.scatter(i + rng.uniform(-.135, .135, len(data[i])), data[i],
                   color=color, alpha=.7, s=3.5, linewidths=0, edgecolors='none', zorder=3)
    ax.set_xlim(-.55, len(data) - .45)
    style_axis(ax)


def bracket(ax, a, b, y, text, span=0.015, fontsize=4.5):
    yrange = ax.get_ylim()[1] - ax.get_ylim()[0]
    dy = span * yrange
    ax.plot([a, a, b, b], [y-dy, y, y, y-dy], color='#333333', lw=.43, clip_on=False)
    # Two separately aligned spans preserve the reference's black/red p/q coding.
    x = (a+b)/2
    if ';' in text:
        p, q = text.split(';')
        ax.annotate(p+';', (x, y), xytext=(0, 1.1), textcoords='offset points',
                    ha='right', va='bottom', fontsize=fontsize, color='#282828')
        ax.annotate(q, (x, y), xytext=(0, 1.1), textcoords='offset points',
                    ha='left', va='bottom', fontsize=fontsize, color='#9E6375')
    else:
        ax.annotate(text, (x, y), xytext=(0, 1.1), textcoords='offset points',
                    ha='center', va='bottom', fontsize=fontsize)


def draw_d(fig, payload):
    xs = [54, 153, 252, 349]
    titles = ['T cells', 'B cells', 'NK cells', 'Myeloid cells']
    colors = [LINEAGE['T cells'], LINEAGE['B cells'], LINEAGE['NK cells'], LINEAGE['Myeloid']]
    limits = [[(35, 105), (0, 42), (0, 22), (0, 72)], [(30, 90), (0, 85), (0, 14), (0, 90)]]
    ticks = [[[40,60,80,100], [0,20,40], [0,10,20], [0,20,40,60]],
             [[30,50,70,90], [0,20,40,60,80], [0,5,10], [0,25,50,75]]]
    anno = {(0,0):[(0,1,84,'0.17;0.23'),(2,3,84,'0.16;0.23'),(1,3,98,'0.066;0.23')],
            (0,1):[(0,1,34,'0.12;0.48')], (0,3):[(1,3,62,'0.066;0.26')],
            (1,1):[(0,2,64,'0.14;0.3'),(1,3,79,'0.15;0.3')],
            (1,3):[(0,2,81,'0.15;0.36'),(2,3,63,'0.18;0.36')]}
    for c in range(4):
        band(fig, xs[c], 10, 83, 12, titles[c], colors[c])
        for r, top in enumerate([42, 141]):
            ax = axes(fig, xs[c], top, 83, 74, name=f'D_{r}_{c}')
            scatter_box(ax, payload[r][c], D_TOP if r == 0 else D_BOTTOM, 100+r*4+c)
            ax.set_ylim(limits[r][c]); ax.set_yticks(ticks[r][c])
            ax.set_xticks(np.arange(4))
            ax.set_xticklabels(['NR.Pre', 'NR.Post', 'R.Pre', 'R.Post'] if r else ['']*4,
                               rotation=45 if r else 0, ha='right' if r else 'center')
            ax.tick_params(axis='x', length=1.5 if r else 0, pad=1.7)
            for a,b,y,text in anno.get((r,c), []):
                bracket(ax,a,b,y,text,fontsize=4.25)
    label(fig, 29, 128, 'Percentage (%)', size=10.6, rotation=90)
    label(fig, 442, 80, 'Nab-PTX', size=10.3, rotation=270, ha='center')
    label(fig, 442, 179, 'Nab-PTX + ATZ', size=10.3, rotation=270, ha='center')


def draw_h(fig, payload):
    xs = [524, 628, 733, 838]
    yranges = [[(-.25,.14),(-.34,.18),(-.30,.34),(-.48,.65)],
               [(-.49,.28),(-.16,.22),(-.45,.67),(-.85,.15)]]
    yticks = [[[-.2,-.1,0,.1],[-.3,-.2,-.1,0,.1],[-.2,-.1,0,.1,.2,.3],[-.4,-.2,0,.2,.4,.6]],
              [[-.4,-.2,0,.2],[-.1,0,.1,.2],[-.4,-.2,0,.2,.4,.6],[-.8,-.6,-.4,-.2,0]]]
    for c,x in enumerate(xs):
        band(fig, x, 10, 77, 12, TREATMENTS[c], BANDS[c])
        for r,top in enumerate([32,130]):
            ax=axes(fig,x,top,77,85 if not r else 84,name=f'H_{r}_{c}')
            values = payload[r][c]
            if isinstance(values, pd.DataFrame):
                names=values['cell_type'].tolist(); yy=values['value'].to_numpy()
            else:
                names=list(CELL_COLORS); yy=np.asarray(values)
            order=np.argsort(yy,kind='stable'); yy=np.asarray(yy)[order]
            names=[names[i] for i in order]
            xx=np.linspace(.45,len(yy)-.45,len(yy))
            ax.vlines(xx,0,yy,colors='#D8D5D6',lw=2.3,alpha=.18,zorder=1)
            for i,(name,value) in enumerate(zip(names,yy)):
                size=5.5 + 14.5*min(abs(value)/.45,1)
                ax.scatter(xx[i],value,s=size,c=CELL_COLORS.get(name,'#888888'),
                           edgecolors='none',linewidths=0,alpha=.88,zorder=3)
            ax.axhline(0,color='#252525',lw=.62)
            ax.axhline(0,color='white',lw=.4,ls=(0,(2,2)))
            ax.set(xlim=(0,len(yy)),ylim=yranges[r][c],xticks=[],yticks=yticks[r][c])
            ax.set_yticklabels([f'{t:.1f}' for t in yticks[r][c]])
            style_axis(ax,full=True)
            ax.tick_params(axis='y',length=1.5,pad=1)
    # Two vertical labels with a red-to-green directional arrow rail.
    for text,y in [('Predictive Index',74),('Therapeutic Index',173)]:
        label(fig,481,y,text,size=10.1,rotation=90,ha='center')
    for top,bottom in [(34,117),(131,214)]:
        center=(top+bottom)/2
        fig.add_artist(FancyArrowPatch((500/W,1-center/H),(500/W,1-(top+2)/H),
                       transform=fig.transFigure,arrowstyle='-|>',mutation_scale=5,
                       linewidth=.45,color='#C66D77'))
        fig.add_artist(FancyArrowPatch((500/W,1-center/H),(500/W,1-(bottom-2)/H),
                       transform=fig.transFigure,arrowstyle='-|>',mutation_scale=5,
                       linewidth=.45,color='#6C9D89'))
        label(fig,493,top+19,'Fav.',size=9.0,rotation=90,ha='center')
        label(fig,493,bottom-20,'Unfav.',size=9.0,rotation=90,ha='center')
    # Five paired columns exactly as in the source (top/bottom within each column).
    legend=[('Myeloid','CD56+ NK'),('pDC','Mast'),('CD4+ T','CD16+ NK'),
            ('Plasma','CD20+ B'),('Bfoc','CD8+ T')]
    for x,pair in zip([533,624,686,760,840],legend):
        for y,name in zip([229,242],pair):
            dot(fig,x,y,CELL_COLORS[name],3.5)
            label(fig,x+6,y,superscript(name),size=9.3)


def dot(fig,x,y,color,diam=3.6):
    # A tiny semantic marker kept in vector space, independent of axes.
    from matplotlib.lines import Line2D
    fig.add_artist(Line2D([x/W],[1-y/H],marker='o',markersize=diam*PX_TO_PT,
                         markeredgewidth=0,color=color,transform=fig.transFigure))


def legend_square(fig,x,y,w,h,color):
    fig.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=fig.transFigure,
                            facecolor=color,edgecolor='#FFFFFF',linewidth=.16))


def draw_e(fig, payload):
    df=payload.copy()
    # An individual square / bar for each time point, two adjacent visits per patient.
    if 'sample_id' not in df and 'sample' in df:
        df['sample_id']=df['sample']
    if 'patient' not in df:
        df['patient']=df['sample_id'].astype(str)
    widths=[207.,274.,146.,126.]; starts=[58.,271.,552.,705.]
    left,right=58.,831.
    x_values=[]; widths_values=[]; groups=[]
    for i, treatment in enumerate(TREATMENTS):
        part=df.loc[df.treatment==treatment].copy()
        if part.empty:
            continue
        step=widths[i]/len(part)
        part['layout_x']=starts[i]+(np.arange(len(part))+.5)*step
        part['layout_w']=step*.84
        groups.append(part)
        band(fig,starts[i],270,widths[i],12,treatment,BANDS[i])
    df=pd.concat(groups,ignore_index=True)
    ax=axes(fig,left,322,right-left,106,name='E_composition')
    ax.set(xlim=(left,right),ylim=(0,100),yticks=[0,20,40,60,80,100],xticks=[])
    style_axis(ax); ax.tick_params(axis='x',length=0)
    ax.set_ylabel('Percentage (%)',labelpad=1.7)
    bottom=np.zeros(len(df))
    # Colors and stack are semantic and consistent with the D header / cell key.
    keys=['Bcells','Myeloid','NKcells','Tcells']
    bar_colors=[LINEAGE['B cells'],LINEAGE['Myeloid'],LINEAGE['NK cells'],LINEAGE['T cells']]
    for key,color in zip(keys,bar_colors):
        ax.bar(df.layout_x,df[key],width=df.layout_w,bottom=bottom,
               color=color,linewidth=0,edgecolor='none')
        bottom+=df[key].to_numpy()
    # Metadata uses its own narrow axes; no negative pseudo-percent axis or crowding.
    meta=axes(fig,left,285,right-left,36,name='E_tracks',off=True)
    meta.set(xlim=(left,right),ylim=(36,0))
    tissue={'breast':'#AA618D','liver':'#D06A86','lung':'#8DAA93',
            'lymph node':'#C1AE55','chest wall':'#B9A9C5'}
    response={'R':'#965F92','NR':'#D7747B'}
    visits={'Pre':'#BDDDE8','Post':'#205E89'}
    cmap=LinearSegmentedColormap.from_list('change',['#5E9DBF','#F8F7F3','#CD5553'])
    for _,row in df.iterrows():
        x=row.layout_x-row.layout_w/2; w=row.layout_w
        meta.add_patch(Rectangle((x,0),w,7,fc=tissue.get(row.get('tissue','breast'),'#AA618D'),lw=0))
        meta.add_patch(Rectangle((x,8.5),w,7,fc=response.get(row.get('response','R'),'#965F92'),lw=0))
        change=float(row.get('tumor_change',0)); change_color=cmap(np.clip((change+1)/2,0,1))
        meta.add_patch(Rectangle((x,17),w,7,fc=change_color,lw=0))
        meta.add_patch(Rectangle((x,27),w,7,fc=visits.get(row.get('timepoint','Pre'),'#BDDDE8'),lw=0))
    # Patient names are one label per visit pair, not duplicated serial IDs.
    for _,part in df.groupby('treatment',sort=False):
        for name,pair in part.groupby('patient',sort=False):
            label(fig,float(pair.layout_x.mean()),432,str(name),size=9.7,rotation=90,ha='center',va='top')
    for start,width in zip(starts,widths):
        fig.add_artist(FancyArrowPatch((start/W,1-470/H),((start+width)/W,1-470/H),
                     transform=fig.transFigure,arrowstyle='<|-|>',mutation_scale=5,
                     linewidth=.55,color='#333333'))
        label(fig,start+width/2,481,r'Tumor size $\Delta$',size=10.5,ha='center')
        label(fig,start,484,'−\nR',size=10.0,ha='left',linespacing=.9)
        label(fig,start+width,484,'+\nNR',size=10.0,ha='right',linespacing=.9)
    # Right rail: independent headings, time points, response, tissues, cells, change.
    for y,text in [(289,'Tissue'),(298,'Response'),(308,'Tumor Change'),(318,'Group')]:
        label(fig,837,y,text,size=9.6)
    legend_square(fig,839,324,8,8,visits['Pre']); label(fig,849,328,'Pre',size=9)
    legend_square(fig,873,324,8,8,visits['Post']); label(fig,883,328,'Post',size=9)
    label(fig,837,344,'Response',size=10)
    for x,name in [(839,'R'),(869,'NR')]:
        legend_square(fig,x,351,8,8,response[name]); label(fig,x+10,355,name,size=9.5)
    label(fig,837,373,'Tissue',size=10)
    for y,name in zip([380,388,396,404,412],tissue):
        legend_square(fig,839,y-4,7,7,tissue[name]); label(fig,848,y,name,size=9.5)
    for y,name in zip([433,443,453,463],['T cells','B cells','NK cells','Myeloid']):
        legend_square(fig,839,y-4,7,7,LINEAGE[name]); label(fig,849,y,name,size=9.6)
    label(fig,881,424,'Change',size=9.8)
    cb=axes(fig,894,430,5,32,name='E_change_scale')
    for i in range(128):
        cb.add_patch(Rectangle((0,i/128),1,1/128,facecolor=cmap(i/127),linewidth=0))
    cb.set(xlim=(0,1),ylim=(0,1))
    cb.set_axis_off()
    for y,t in [(432,'1'),(446,'0'),(461,'−1')]:
        label(fig,903,y,t,size=9.4)
    return df


def draw_f(fig, payload):
    label(fig,57,533,'Immune cell clusters',size=10.4)
    ax=axes(fig,42,547,144,129,name='F_embedding',off=True)
    if isinstance(payload,pd.DataFrame):
        df=payload
    else:
        df=pd.DataFrame(payload)
    for name,color in CLUSTER_COLORS.items():
        part=df[df.cluster==name]
        if len(part):
            ax.scatter(part.x,part.y,s=.38,alpha=.40,c=color,linewidths=0,
                       edgecolors='none',rasterized=False)
    # Coordinates are constructed to the target footprint; no fitting / deformation.
    # These are simulated normalized layout coordinates; the target footprint
    # is rectangular, unlike the equal-aspect axes for a measured embedding.
    ax.set(xlim=(.04,.92),ylim=(.10,1.05),aspect='auto')
    label(fig,35,686,'Cell cluster',size=10.3)
    left=['CD4+ T cell','CD8+ T cell','CD56+ NK cell','CD16+ NK cell','pDC']
    right=['CD20+ B cell','Follicular B cell','Plasma cell','Myeloid cell','Mast cell']
    for x,names in [(36,left),(118,right)]:
        for y,name in zip([698,708,718,728,738],names):
            dot(fig,x,y,CLUSTER_COLORS[name],3.4)
            label(fig,x+5,y,superscript(name),size=9.1)


def draw_g(fig,payload):
    xs=[233,409,585,762]
    titles=['CD4+ T cells','CD20+ B cells','Bfoc cells','Plasma cells',
            'CD8+ T cells','Myeloid cells (cDC,mono,macro)','CD56+ NK cells','CD16+ NK cells']
    limits=[(0,115),(-5,85),(-5,40),(-5,85),(0,100),(-5,160),(-.8,12),(-3,44)]
    ticks=[[0,50,100],[0,50],[0,20,40],[0,30,60],[0,50,100],[0,50,100],[0,5,10],[0,20,40]]
    labels={0:[(0,1,85,'0.16;0.64')],4:[(2,3,69,'0.14;0.28'),(4,6,69,'0.14;0.28')],
            5:[(1,3,109,'0.072;0.29')],7:[(5,7,32,'0.095;0.38')]}
    for i in range(8):
        row,col=divmod(i,4); x=xs[col]; top=535 if not row else 638
        title_y=536 if not row else 637
        title_text=superscript(titles[i])
        label(fig,x+3,title_y,title_text,size=10.6 if i!=5 else 9.3,va='bottom')
        ax=axes(fig,x,535 if not row else 638,147,78 if not row else 83,name=f'G_{i}')
        scatter_box(ax,payload[i],G_COLORS,1000+i,width=.6)
        ax.set_ylim(limits[i]); ax.set_yticks(ticks[i]); ax.set_xticks(range(8))
        ax.set_xticklabels(['']*8); ax.tick_params(axis='x',length=1.2)
        for a,b,y,text in labels.get(i,[]):
            bracket(ax,a,b,y,text,fontsize=4.5)
    label(fig,207,635,'Percentage (%)',size=10.5,rotation=90,ha='center')
    # Pair treatment columns with tiny colored markers, preserving the source order.
    for x,j in zip([235,313,395,452,521,626,731,822],[0,1,6,7,2,3,4,5]):
        dot(fig,x,741,G_COLORS[j],3.2)
        label(fig,x+5,741,G_LABELS[j],size=7.1)


def build_figure():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig,'D',22,17); panel(fig,'H',451,17)
    panel(fig,'E',22,274); panel(fig,'F',22,533); panel(fig,'G',192,533)
    dspec=d_box_data(); gspec=g_box_data()
    d=[[dspec[r*4+c]['values'] for c in range(4)] for r in range(2)]
    g=[p['values'] for p in gspec]
    e,_=e_composition_data(); e=e.rename(columns={'time':'timepoint'})
    f=f_embedding_data().copy()
    f['cluster']=f.cell_type.map(lambda name: name.replace(' T cell','+ T cell').replace(' NK cell','+ NK cell').replace(' B cell','+ B cell') if name.startswith('CD') else name)
    hdf=h_index_data()
    hdf['cell_type']=hdf.cell_type.map(lambda n:n.replace(' NK','+ NK').replace(' T','+ T').replace(' B','+ B') if n.startswith('CD') else n)
    h=[[hdf.loc[(hdf.row==r)&(hdf.treatment==TREATMENTS[c]),['cell_type','value']].copy() for c in range(4)] for r in range(2)]
    draw_d(fig,d); draw_h(fig,h); df_e=draw_e(fig,e); draw_f(fig,f); draw_g(fig,g)
    export_source(d,g,df_e,f,h)
    return fig


def export_source(d,g,e,f,h):
    data=ROOT/'source_data'; data.mkdir(exist_ok=True)
    e.to_csv(data/'composition_demo.csv',index=False)
    f.to_csv(data/'embedding_demo.csv',index=False)
    rows=[]
    for r in range(2):
        for c in range(4):
            for group,vals in enumerate(d[r][c]):
                for j,val in enumerate(vals):
                    rows.append({'panel':'D','row':r,'cell_type':['T cells','B cells','NK cells','Myeloid'][c],
                                 'group':['NR.Pre','NR.Post','R.Pre','R.Post'][group], 'replicate':j,'value':float(val)})
    for i,groups in enumerate(g):
        for k,vals in enumerate(groups):
            for j,val in enumerate(vals):
                rows.append({'panel':'G','row':i//4,'cell_type':['CD4 T','CD20 B','Bfoc','Plasma','CD8 T','Myeloid','CD56 NK','CD16 NK'][i],
                             'group':G_LABELS[k],'replicate':j,'value':float(val)})
    pd.DataFrame(rows).to_csv(data/'boxplots_demo.csv',index=False)
    rows=[]
    for r in range(2):
        for c in range(4):
            part=h[r][c].copy() if isinstance(h[r][c],pd.DataFrame) else pd.DataFrame({'cell_type':list(CELL_COLORS),'value':h[r][c]})
            part['index']='Predictive' if not r else 'Therapeutic'; part['treatment']=TREATMENTS[c]; rows.append(part)
    pd.concat(rows,ignore_index=True).to_csv(data/'indices_demo.csv',index=False)


def audit_figure(fig):
    """Inspect full canvas and title placements, keep source data provenance explicit."""
    fig.canvas.draw()
    report={'version':2,'backend':'Python / Matplotlib','canvas_grid':[int(W),int(H)],
            'size_mm':[183,round(183*H/W,3)],'dpi':600,
            'data_status':'Synthetic visual examples; no original numeric data recovered.',
            'statistics':'P/q strings transcribed as reference design annotations only; not calculated.',
            'embedding':'Synthetic irregular islands; not a computed UMAP.',
            'axis_frames':{ax.get_label():[round(v,4) for v in ax.get_position().bounds] for ax in fig.axes},
            'checks':{'fixed_canvas_no_tight_crop':True,'semantic_lineage_colors_consistent':True,
                      'H_regression_lines_removed':True,'D_panel_specific_scales':True,'G_panel_specific_distributions':True,
                      'F_G_width_ratio_restored':True,'footer_removed':True},
            'source_data_files':['composition_demo.csv','embedding_demo.csv','boxplots_demo.csv','indices_demo.csv']}
    (ROOT/'figure_manifest.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    return report
