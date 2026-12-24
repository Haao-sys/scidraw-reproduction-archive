"""Reference-shaped demonstration data for volcano, enrichment and heatmaps.

Values are reproducible design data. Reference count and p-value annotations
are display labels rather than the result of inference from these data.
"""
import csv
import json
import numpy as np
from scipy.ndimage import gaussian_filter
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyBboxPatch
from layout import (BASE, W, H, PT, TEAL, PURPLE, GOLD, LAVENDER, MINT,
                    INK, axes, text)


def save_csv(filename, header, rows):
    (BASE/'data').mkdir(exist_ok=True)
    with (BASE/'data'/filename).open('w', encoding='utf-8', newline='') as f:
        writer=csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def volcano_data():
    rng=np.random.default_rng(7319)
    # The source has a dense grey floor and two very unequal vertical lobes.
    n=5300
    x=rng.normal(0,1.42,n)
    y=np.clip(.10+.22*np.abs(x)+rng.normal(0,.16,n),0,1.24)
    gray=np.column_stack([x,y])
    n=1913
    mode=rng.choice(3,n,p=[.58,.31,.11])
    xp=np.empty(n)
    yp=np.empty(n)
    for j in range(n):
        if mode[j]==0:
            yp[j]=1.35+rng.gamma(1.4,3.75)
            xp[j]=-.82-.013*yp[j]-abs(rng.normal(0,.13+.006*yp[j]))
        elif mode[j]==1:
            xp[j]=-.62-rng.exponential(.85)
            yp[j]=1.3+rng.exponential(.58)
        else:
            xp[j]=-.62-rng.exponential(.6)
            yp[j]=1.3+rng.exponential(1.5)
    mask=yp>24.1
    yp[mask]=rng.uniform(16,23.3,mask.sum())
    neg=np.column_stack([np.clip(xp,-8.7,-.59),yp])
    n=1389
    mode=rng.choice(3,n,p=[.40,.48,.12])
    xp=np.empty(n)
    yp=np.empty(n)
    for j in range(n):
        if mode[j]==0:
            yp[j]=1.35+rng.gamma(1.2,1.8)
            xp[j]=.65+.035*yp[j]+abs(rng.normal(0,.22))
        elif mode[j]==1:
            xp[j]=.62+rng.exponential(1.05)
            yp[j]=1.35+rng.exponential(.31)
        else:
            xp[j]=.62+rng.exponential(.32)
            yp[j]=1.3+rng.exponential(1.8)
    yp=np.minimum(yp,11.4)
    pos=np.column_stack([np.clip(xp,.59,6.6),yp])
    # Sparse outliers reproduce the source's asymmetric silhouette.
    neg=np.vstack([neg,[[-8.7,11.5],[-7.0,5.6],[-3.8,12.8],[-7.5,1.5]]])
    pos=np.vstack([pos,[[1.55,16.0],[3.3,11.0],[7.1,7.2],[5.3,2.9]]])
    return gray,neg,pos


def draw_volcano(fig):
    ax=axes(fig,89,44,355,356,'A_volcano')
    gray,neg,pos=volcano_data()
    for values,color in [(gray,'#AAAAAA'),(neg,PURPLE),(pos,TEAL)]:
        ax.scatter(values[:,0],values[:,1],s=(6.8*PT)**2,
                   c=color,edgecolors='none',alpha=.96,rasterized=True,zorder=2)
    ax.set_xlim(-9,9)
    ax.set_ylim(-2,27)
    ax.set_xticks(np.arange(-8,9,2))
    ax.set_yticks(np.arange(0,26,5))
    ax.spines[['top','right']].set_visible(True)
    ax.tick_params(direction='out',pad=2)
    ax.set_xlabel('log2(Fold change)',fontweight='bold',labelpad=4)
    ax.set_ylabel('-log10(Adjusted P value)',fontweight='bold',labelpad=3)
    for x in [-np.log2(1.5),np.log2(1.5)]:
        ax.axvline(x,color=INK,lw=.65,ls=(0,(3,2)),zorder=4)
    ax.axhline(-np.log10(.05),color=INK,lw=.65,ls=(0,(2,2)),zorder=4)
    ax.text(-8.58,25.9,'Downregulated\n1.5 FC: 1917',fontsize=20*PT,
            fontweight='bold',ha='left',va='top',linespacing=1.1)
    ax.text(8.58,25.9,'Upregulated\n1.5 FC: 1393',fontsize=20*PT,
            fontweight='bold',ha='right',va='top',linespacing=1.1)
    ax.text(-.47,10.85,'GPX4',fontsize=21*PT,fontweight='bold',zorder=6)
    ax.text(-.14,3.42,'FBXW4',fontsize=21*PT,fontweight='bold',zorder=6)
    rows=[]
    for name,values in [('nonsignificant_demo',gray),('down_demo',neg),('up_demo',pos)]:
        rows.extend((name,float(x),float(y)) for x,y in values)
    save_csv('volcano_demo.csv',['display_group','log2FC','neg_log10_adjusted_p_demo'],rows)
    return ax


GO_TERMS=[
    'Response to reactive oxygen species',
    'Proteasome-mediated ubiquitin-dependent protein catabolic process',
    'Methylation',
    'Oxidative phosphorylation',
    'Mitochondrial translation',
    'Transcription repressor complex',
    'Protein-DNA complex',
    'Oxidoreductase complex',
    'Proteasome complex',
    'Methyltransferase complex',
    'Methyltransferase activity',
    'General transcription initiation factor binding',
    'Ubiquitin-ubiquitin ligase activity',
    'Iron-sulfur cluster binding',
    'Ubiquitin binding',
]


def draw_enrichment(fig):
    ax=axes(fig,597,19,663,671,'B_enrichment')
    values=[3.45,3.85,4.23,8.10,8.36,2.30,3.95,7.10,4.05,8.85,
            2.88,4.00,3.64,3.80,4.42]
    counts=[58,62,67,100,62,45,30,64,71,25,42,32,9,28,64]
    ys=np.arange(15)[::-1]
    colors=[GOLD]*5+[LAVENDER]*5+[MINT]*5
    ax.barh(ys,values,height=.58,color=colors,edgecolor='none',zorder=1)
    for y,label in zip(ys,GO_TERMS):
        ax.text(.36,y,label,va='center',ha='left',fontsize=23*PT,clip_on=False,zorder=5)
    # A separate count column is intentionally left of the zero line.
    for y,n,color in zip(ys,counts,colors):
        ax.scatter(-.38,y,s=(np.sqrt(n)*3.45*PT)**2,c=color,
                   edgecolors=INK,linewidths=.6,clip_on=False,zorder=7)
    ax.set_xlim(0,10)
    ax.set_ylim(-.85,14.45)
    ax.set_xticks(np.arange(0,11,2))
    ax.set_yticks([])
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['left','bottom']].set_color('#929292')
    ax.spines[['left','bottom']].set_linewidth(.65)
    ax.tick_params(axis='x',color='#929292',pad=2)
    ax.set_xlabel('-log10(p.adjust)',fontsize=21*PT,fontweight='bold',labelpad=0)
    # Category strips align to five consecutive rows, with source-like gaps.
    for label,top,height,color in [('BP',31,200,GOLD),('CC',247,199,LAVENDER),
                                  ('MF',473,198,MINT)]:
        patch=FancyBboxPatch((505/W,1-(top+height)/H),31/W,height/H,
                              boxstyle='round,pad=0,rounding_size=0.003',
                              transform=fig.transFigure,facecolor=color,edgecolor='none')
        fig.add_artist(patch)
        text(fig,520.5,top+height/2,label,size=17,fontweight='bold',ha='center')
    text(fig,1159,536,'Count',size=17)
    from matplotlib.lines import Line2D
    for y,n,label in [(568,9,'9.00'),(598,30,'30.00'),(636,100,'100.00')]:
        fig.add_artist(Line2D([1183/W],[1-y/H],transform=fig.transFigure,
                             marker='o',markersize=np.sqrt(n)*3.45*PT,
                             markerfacecolor='black',markeredgecolor='black',linestyle='none'))
        text(fig,1209,y,label,size=17)
    save_csv('enrichment_display.csv',['ontology','term','neg_log10_p_adjust_display','count_display'],
             [(g,t,v,n) for g,t,v,n in zip(['BP']*5+['CC']*5+['MF']*5,GO_TERMS,values,counts)])
    return ax


def heatmap_data():
    rng=np.random.default_rng(38167)
    n,m=800,150
    x=np.linspace(-3,3,m)[None,:]
    depth=np.linspace(0,1,n)[:,None]
    # Fine horizontal texture, weak narrow central signal in the negative control.
    row_gain=rng.lognormal(-.02,.23,(n,1))
    igg=.08+.04*np.exp(-4*depth)+.025*rng.normal(size=(n,m))
    igg+=.85*np.exp(-.5*(x/(.38-.14*depth))**2)*np.exp(-2.9*depth)
    igg+=.20*np.exp(-1.5*depth)*gaussian_filter(rng.normal(size=(n,m)),sigma=(.15,1.0))
    igg=np.clip(igg*row_gain,0,2)
    # A broad high signal at the top gradually narrows and fades toward the bottom.
    width=.15+.56*np.exp(-4.5*depth)
    amplitude=10.5*np.exp(-4.4*depth**1.4)+.10
    peak=amplitude*np.exp(-.5*(x/width)**2)
    diffuse=2.1*np.exp(-1.9*depth)*np.exp(-.5*(x/1.55)**2)
    texture=.24*rng.normal(size=(n,m))+1.1*gaussian_filter(rng.normal(size=(n,m)),sigma=(.15,1))
    baseline=.08+.8*np.exp(-4*depth)
    texture*=np.exp(-3*depth)
    gain=1+rng.uniform(-.14,.14,(n,1))*np.exp(-2*depth)
    zbtb=np.clip((baseline+peak+diffuse+texture)*gain,0,14)
    return igg,zbtb


def draw_heatmaps(fig):
    # The source red-yellow-light-cyan-blue map is retained to match the supplied
    # visual language; this is a reconstruction rather than a palette redesign.
    cmap=LinearSegmentedColormap.from_list('reference_heatmap',
       [(0,'#BC0028'),(.16,'#E92E2E'),(.34,'#FA7046'),(.53,'#F6DB80'),
        (.64,'#FCF8B8'),(.75,'#7DC5DC'),(.88,'#528FC5'),(1,'#343996')],N=256)
    igg,zbtb=heatmap_data()
    (BASE/'data').mkdir(exist_ok=True)
    np.savez_compressed(BASE/'data'/'heatmaps_demo.npz',IgG=igg,ZBTB10=zbtb,
                        gene_distance_kb=np.linspace(-3,3,igg.shape[1]))
    specs=[('IgG',38,126,171,2.,igg),('ZBTB10',234,134,375,14.,zbtb)]
    for label,left,width,cbarleft,vmax,values in specs:
        ax=axes(fig,left,545,width,725,'C_heatmap_'+label)
        im=ax.imshow(values,cmap=cmap,vmin=0,vmax=vmax,interpolation='nearest',
                     aspect='auto',extent=[-3,3,0,len(values)],rasterized=True)
        ax.set_xticks([-3,0,3])
        ax.set_xticklabels(['-3.0','TSS','3.0Kb'],fontsize=18*PT)
        ax.tick_params(axis='x',length=0,pad=2)
        ax.set_yticks([])
        ax.spines[['top','right','left','bottom']].set_visible(True)
        for s in ax.spines.values():s.set_linewidth(.45)
        ax.set_xlabel('Gene distance (bp)',fontsize=18*PT,labelpad=1)
        ax.set_title(label,fontsize=20*PT,pad=3)
        cax=axes(fig,cbarleft,545,12,725,'C_colorbar_'+label)
        ticks=np.arange(0,2.01,.25) if label=='IgG' else np.arange(0,14,2)
        cb=fig.colorbar(im,cax=cax,ticks=ticks)
        cb.ax.tick_params(labelsize=17*PT,length=0,pad=2)
        cb.outline.set_linewidth(.4)
        if label=='IgG':cb.ax.set_yticklabels([f'{v:.2f}' for v in ticks])
    return igg,zbtb


def draw_discovery(fig):
    draw_volcano(fig)
    draw_enrichment(fig)
    draw_heatmaps(fig)
