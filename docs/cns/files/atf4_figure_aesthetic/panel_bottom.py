"""Reference-estimated visual data for j, l, m; not experimental results."""
import json
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi
import matplotlib as mpl
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from layout import BASE,W,H,PT,axes,text,simple_axis,CONTROL,MUTANT

GO_TERMS = [
 'Neuron fate specification', 'Glial cell fate specification',
 'Retrograde trans-synaptic signalling', 'Amino acid import across plasma membrane',
 'Cellular response to UVB', 'Retrograde trans-synaptic signalling by\ntrans-synaptic protein complex',
 'Regulation of nuclear-transcribed mRNA catabolic\nprocess, deadenylation-dependent decay',
 'Glial cell fate commitment', 'Lung secretory cell differentiation',
 'Translation at presynapse', 'Translation at synapse', 'Translation at postsynapse',
 'Response to UVB',
 'DNA damage response, signal transduction by p53-class\nmediator resulting in transcription of p21-class mediator',
 'DNA damage response, signal transduction\nresulting in transcription',
 'Cellular response to gamma-radiation',
 'Regulation of cyclin-dependent protein\nserine/threonine kinase activity',
 'Regulation of cyclin-dependent protein kinase activity', 'Cellular response to UV',
 'Intrinsic apoptotic signalling pathway\nby p53-class mediator']

def draw_go(fig):
    cmap=LinearSegmentedColormap.from_list('go_reference',['#D76B6B','#AC8196','#458EB7'])
    norm=Normalize(.0003,.0022)
    activated={4:(.75,5,.00042),6:(.715,12,.0013),12:(.43,4,.0011),
      13:(.401,2,.0016),14:(.401,2,.00165),15:(.274,5,.0010),16:(.233,8,.00092),
      17:(.225,8,.0011),18:(.210,8,.0021),19:(.16,6,.00135)}
    suppressed={0:(.835,8,.00045),1:(.802,6,.00055),2:(.802,6,.00075),
      3:(.802,6,.00135),5:(.751,5,.00072),7:(.701,10,.0006),8:(.667,2,.0016),
      9:(.607,20,.00130),10:(.589,20,.0014),11:(.589,20,.0014)}
    records=[]
    for name,x,d in [('Activated',290,activated),('Suppressed',512,suppressed)]:
        ax=axes(fig,x,1018,218,365,name='j_'+name)
        ax.set(xlim=(.13,.87),ylim=(19.6,-.6),xticks=[.2,.4,.6,.8],yticks=range(20))
        ax.set_xticks(np.arange(.2,.81,.1),minor=True)
        ax.set_yticklabels([])
        ax.tick_params(axis='y',length=0)
        ax.tick_params(axis='x',labelsize=13*PT,length=2)
        ax.tick_params(axis='x',which='minor',length=0)
        ax.set_axisbelow(True)
        ax.grid(True,axis='both',which='major',color='#EAEAEA',lw=.65)
        ax.grid(True,axis='x',which='minor',color='#EAEAEA',lw=.65)
        for s in ax.spines.values():s.set(linewidth=.5,color='#666666')
        for row,(ratio,count,pval) in d.items():
            ax.scatter(ratio,row,s=count*.88,c=[cmap(norm(pval))],edgecolor='#171717',linewidth=.67,zorder=3)
            records.append(dict(panel='j',direction=name,term=GO_TERMS[row].replace('\n',' '),
                ratio_display_estimate=ratio,count_display_estimate=count,adjusted_p_display_estimate=pval))
        fig.add_artist(Rectangle((x/W,1-1018/H),218/W,13/H,transform=fig.transFigure,
                fc='#D6D6D6',ec='#666666',lw=.5))
        text(fig,x+109,1011.5,name,ha='center',size=13)
    for i,term in enumerate(GO_TERMS):
        y=1018+(i+.6)/20.2*365
        multiline='\n' in term
        t=text(fig,284,y,term,ha='right',size=10.10 if multiline else 10.65,linespacing=.81)
        if i in [4,12,13,14,15,16,17,18,19]:
            t.set_bbox(dict(boxstyle='square,pad=0.06',fc='none',ec='#ED1735',lw=.65))
    text(fig,510,1418,'Gene ratio',size=13,ha='center')
    text(fig,741,1108,'Adjusted\n$P$ value',size=13,va='top',linespacing=1.0)
    cax=axes(fig,743,1133,14,62,name='j_colorbar')
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_ticks([.0005,.0010,.0015,.0020]); cb.ax.invert_yaxis()
    cb.ax.set_yticklabels(['0.0005','0.0010','0.0015','0.0020'])
    cb.ax.tick_params(labelsize=12.5*PT,pad=1,length=1.8,width=.4,color='white');cb.outline.set_linewidth(.4)
    text(fig,743,1214,'Count',size=13)
    for y,count in zip([1231,1244,1258,1274],[5,10,15,20]):
        fig.add_artist(Line2D([752/W],[1-y/H],marker='o',linestyle='none',markerfacecolor='white',
                  markeredgecolor='#222222',markeredgewidth=.65,markersize=np.sqrt(count*.88),transform=fig.transFigure))
        text(fig,763,y,str(count),size=12.5)
    pd.DataFrame(records).to_csv(BASE/'source_data/go_display_estimates.csv',index=False)

VOLCANO_COLORS={'Down':'#61C7CE','None':'#EBD45B','Up':'#FF976B'}

def extract_volcano():
    path=BASE/'source_data/volcano_display_pixels.csv'
    if path.exists(): return pd.read_csv(path,keep_default_na=False)
    im=np.asarray(Image.open(BASE/'source_data/reference.png').convert('RGB'),dtype=float)
    scale=im.shape[1]/W
    x0,y0,x1,y1=[int(v*scale) for v in (130,1458,611,1744)]
    crop=im[y0:y1,x0:x1]
    # Dense colored foreground is redrawn as graphical samples. One printed
    # point can supply many rows: these MUST NOT be counted as observations.
    r,g,b=crop.transpose(2,0,1)
    down=(g>r+25)&(b>r+25)&(g>115)
    neutral=(r>170)&(g>145)&(g>b+30)&(r-g<76)
    up=(r>180)&(r>g+45)&(g>b+18)&~neutral
    mask=down|neutral|up
    nearest=np.where(down,0,np.where(neutral,1,2))
    rng=np.random.default_rng(90023)
    yy,xx=np.nonzero(mask)
    keep=rng.random(len(xx))<.80
    yy,xx=yy[keep],xx[keep]
    px=(xx+x0+.5)/scale;py=(yy+y0+.5)/scale
    rgb=crop[yy,xx]/255
    df=pd.DataFrame(dict(x_display=px,y_display=py,group=np.array(list(VOLCANO_COLORS))[nearest[yy,xx]],
       log_fold_change_display_estimate=(px-370)/45.1,neg_log10_p_display_estimate=(1741-py)/9.5,
       r=rgb[:,0],g=rgb[:,1],b=rgb[:,2]))
    df.to_csv(path,index=False)
    return df

def draw_volcano(fig):
    ax=axes(fig,128,1454,487,291,name='l_volcano')
    ax.set(xlim=(-5.36,5.43),ylim=(-.55,30.1),xticks=[-5,-2.5,0,2.5,5],yticks=[0,10,20,30])
    simple_axis(ax)
    ax.set_xlabel('log(fold change)',labelpad=2)
    ax.set_ylabel(r'$-\log_{10}$($P$-value)',labelpad=3)
    df=extract_volcano()
    for group,color in VOLCANO_COLORS.items():
        d=df[df.group==group]
        ax.scatter(d.log_fold_change_display_estimate,d.neg_log10_p_display_estimate,
               c=d[['r','g','b']].to_numpy(),s=(1.25*PT)**2,edgecolors='none',alpha=1,rasterized=True)
    # Top-censored black marks are transcribed as visual locations only.
    top_x=np.r_[np.linspace(-.75,-.32,7),np.linspace(.16,1.01,15),[1.12,1.47,1.61,1.97,2.26]]
    ax.scatter(top_x,np.full(len(top_x),29.78),s=(4.8*PT)**2,c='black',linewidths=0)
    ax.scatter([4.92,4.92],[0,.25],s=3.5,c='black',linewidths=0)
    ax.axhline(1.3,color='#555555',lw=.65,ls=(0,(3,3)))
    ax.axvline(-.58,color='#888888',lw=.55,ls=(0,(6,6)))
    ax.axvline(.42,color='#888888',lw=.55,ls=(0,(6,6)))
    ann=[('Smarca5',.45,29.7,1.90,29.10),('Smc4',.27,24.3,-.65,26.4),
      ('Polk',.66,21.2,1.10,26.3),('Smarce1',.33,20.4,-1.07,22.1),
      ('Ccnd1',.34,18.5,2.20,23.3),('Ercc5',.51,16.8,1.28,19.0),
      ('Fxr1',.41,18.6,-.75,17.3),('Atf4',-1.65,15.0,-2.47,13.2),
      ('Setd2',.25,15.2,-1.30,13.0),('Epc2',.35,14.9,2.18,14.95),
      ('Pold3',.29,12.0,1.18,13.0),('Polq',.31,11.3,-.58,9.15),
      ('Rad21',.17,7.10,1.19,7.86),('Cirbp',-.69,7.80,-1.67,5.62),
      ('Ebf1',-1.12,2.68,-2.93,4.97),('Uba52',-.57,1.44,-.10,3.27),
      ('Bcl6',-.73,.70,-2.08,.55)]
    for name,x,y,lx,ly in ann:
        ax.scatter(x,y,marker=(8,2,0),s=17,c='#B94343',linewidths=.65,zorder=5)
        ax.annotate(name,xy=(x,y),xytext=(lx,ly),fontsize=10.8*PT,fontstyle='italic',
            color='#AD43DD',ha='left',va='center',zorder=6,
            bbox=dict(fc='white',ec='none',pad=.25),
            arrowprops=dict(arrowstyle='-',color='#C784E8',lw=.8,shrinkA=1,shrinkB=2))
    for x,name in zip([204,258,310],['Down','None','Up']):
        fig.add_artist(Line2D([x/W],[1-1439/H],marker='o',linestyle='none',
            markerfacecolor=VOLCANO_COLORS[name],markeredgewidth=0,markersize=2.0,transform=fig.transFigure))
        text(fig,x+7,1439,name,size=13)
    pd.DataFrame(ann,columns=['gene','x_display_value','y_display_value','label_x','label_y']).to_csv(
            BASE/'source_data/volcano_annotations_display_estimates.csv',index=False)

def draw_dots(fig):
    genes=['Bcl6','Ebf1','Atf4','Apc2','Cars','Uba52','Cirbp','Ate1','Rtn1','Ppp2r2b',
           'Rpl37','Rps27','Epha5','Nedd4l','Wdr76','Ckb','Bach2']
    fractions=np.array([[7,10,21,17,20,19,34,38,37,46,64,65,68,85,79,79,86],
                        [5,5,8,13,15,17,25,29,33,39,64,57,56,85,78,79,85]])
    means=np.array([[.10,.10,.23,.15,.18,.20,.32,.35,.39,.64,.79,.75,1.17,1.52,1.05,1.08,1.72],
                    [.08,.06,.08,.10,.11,.14,.21,.26,.29,.44,.60,.52,.81,1.30,.94,.90,1.48]])
    ax=axes(fig,750,1625,464,58,name='m_dotplot')
    norm=Normalize(0,1.7);cmap=mpl.colormaps['Reds']
    for row in range(2):
        ax.scatter(np.arange(len(genes)),np.full(len(genes),row),s=(fractions[row]/80*7.0)**2,
                   c=means[row],cmap=cmap,norm=norm,edgecolors='#444444',linewidth=.48)
    ax.set(xlim=(-.8,16.8),ylim=(1.9,-.9),xticks=range(17),yticks=[0,1],yticklabels=[CONTROL,MUTANT])
    ax.set_xticklabels(genes,rotation=90,fontstyle='italic')
    ax.tick_params(axis='both',length=0,pad=3,labelsize=13.8*PT,labelcolor='#222222')
    for spine in ax.spines.values():spine.set(linewidth=.5,color='#444444')
    text(fig,1294,1546,'Fraction of cells\nin group (%)',size=13,ha='center',linespacing=1.05)
    for x,fraction in zip([1248,1276,1304,1333],[20,40,60,80]):
        fig.add_artist(Line2D([x/W],[1-1583/H],marker='o',linestyle='none',markerfacecolor='#909090',
                  markeredgecolor='#444444',markeredgewidth=.5,markersize=fraction/80*7.0,transform=fig.transFigure))
        text(fig,x,1610,str(fraction),size=13,ha='center')
        fig.add_artist(Line2D([x/W,x/W],[1-1595/H,1-1601/H],lw=.5,color='#555555',transform=fig.transFigure))
    text(fig,1294,1646,'Mean expression\nin group',size=13,ha='center',linespacing=1.05)
    cax=axes(fig,1240,1669,111,15,name='m_colorbar')
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal')
    cb.set_ticks([.5,1.0,1.5]);cb.ax.tick_params(labelsize=12*PT,pad=1,length=2,width=.4)
    cb.outline.set_linewidth(.4)
    data=[dict(gene=g,group=['control','conditional deletion'][row],fraction_display_estimate=fractions[row,i],
       mean_expression_display_estimate=means[row,i]) for row in range(2) for i,g in enumerate(genes)]
    pd.DataFrame(data).to_csv(BASE/'source_data/dotplot_display_estimates.csv',index=False)

def draw_bottom(fig):
    draw_go(fig);draw_volcano(fig);draw_dots(fig)
