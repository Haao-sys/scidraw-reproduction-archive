"""Panel J: reference-aligned six-column aesthetic reconstruction.

All numeric values are visual estimates and deterministic demonstration replicates.
Red symbols are transcribed placement examples, not tests of these example data.
"""
from pathlib import Path
import csv
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from layout import W, H, PT, BLUE, CYCLE, axes, text, swatch

BASE = Path(__file__).resolve().parent
GROUPS = [
    ('Progenitors', 972., 1080., ['RG_1','RG_2','RG_3','InhIP_1','InhIP_2','InhIP_3']),
    ('Excitatory\nneurons', 1094., 1239., ['Im ExN_1','Im ExN_2','Im ExN_3','Im L5–6 ExN_1','Im L5–6 ExN_2','L5–6 ExN_1','L5–6 ExN_2','Im L6 ExN']),
    ('Inhibitory\nneurons',1254.,1418.,['Im InhN_1','Im InhN_2','Im InhN_3','Sst InhN','Im D1–D2 InhN','SI InhN','D1–D2 InhN','Lhx8 InhN','CEA–BST InhN']),
    ('Other',1434.,1488.,['Cajal–Retzius','OPC','MG'])]
ALL = np.array([
 [.082,.083,.086],[.070,.071,.074],[.018,.014,.015],[.063,.062,.055],[.029,.030,.024],[.013,.015,.011],
 [.060,.064,.067],[.071,.081,.082],[.024,.030,.028],[.080,.083,.087],[.083,.088,.089],[.012,.009,.008],[.005,.006,.003],[.050,.056,.055],
 [.024,.024,.027],[.038,.038,.037],[.040,.045,.044],[.032,.035,.034],[.027,.025,.018],[.032,.040,.035],[.030,.031,.022],[.023,.026,.020],[.015,.017,.010],
 [.012,.011,.012],[.002,.005,.002],[.001,.003,.003]])
NORMALIZED = np.array([
 [.02,.01],[.01,.03],[-.04,.03],[-.10,-.02],[-.06,-.02],[-.03,-.02],
 [.01,.02],[.04,.04],[.14,.20],[.02,.10],[-.02,-.04],[-.09,-.18],[.10,-.07],[-.02,-.03],
 [-.01,.02],[-.06,-.06],[-.06,-.06],[-.02,-.03],[-.07,-.04],[.12,.07],[-.02,-.12],[.06,.00],[.10,.01],
 [.17,.08],[.10,.40],[.14,.06]])
G1 = np.array([.004,.34,.004,.23,.007,.005, .78,.94,.97,.92,.96,.98,.98,.98, .87,.81,.81,.85,.88,.97,.97,.97,.97, .97,.20,.47])
S = np.array([.31,.56,.24,.44,.22,.22, .19,.045,.015,.065,.025,.010,.008,.011, .10,.16,.16,.12,.08,.017,.015,.015,.019, .015,.50,.27])
PHASE_COLORS = [['#e7edf6','#a3b9df','#5b7fba'], ['#fff8d5','#f6e85b','#aba32b'], ['#fce4dc','#f47d6d','#a86357']]
# Reference symbol locations, recorded separately from numeric examples.
ANNOTATIONS = {
 'All nuclei': [(8,'*',.041),(9,'#',.101),(10,'#',.104),(11,'#*',.019),(12,'*',.011),(13,'*',.069),
                (16,'#',.069),(19,'#',.071),(20,'#',.040),(22,'#',.022),(23,'#*',.029),(25,'#*',.009)],
 'Normalized to WT':[(8,'*',.43),(9,'#',.10),(10,'#',.10),(11,'#*',.10),(12,'*',.16),(13,'*',.16),
                      (16,'#',.21),(19,'#',.46),(20,'#',.16),(22,'#',.24),(23,'#*',.64),(25,'#*',.59)],
 'G0/G1':[(1,'#*',.41),(3,'#*',.31),(6,'*',.85),(9,'*',.96)],
 'S':[(3,'*',.49),(6,'*',.23),(9,'*',.10)]}


def _rows():
    out=[]
    for group,start,end,names in GROUPS:
        step=(end-start)/len(names)
        for j,name in enumerate(names):
            out.append({'group':group.replace('\n',' '),'name':name,'y':start+step*(j+.5)})
    return out


def _demo_data():
    rng=np.random.default_rng(7102026)
    rows=_rows()
    n=len(rows)
    all_reps=np.empty((n,3,3)); norm_reps=np.full((n,3,3),np.nan)
    phase_reps=np.empty((n,3,3,3))
    for i in range(n):
        base=np.array([G1[i],S[i],1-G1[i]-S[i]])
        for g in range(3):
            all_reps[i,g]=np.clip(ALL[i,g]+rng.normal(0,max(.0009,.033*ALL[i,g]),3),.0003,None)
            if g>0:
                width=.026 if i not in [8,11,12,19,23,24,25] else .11
                norm_reps[i,g]=NORMALIZED[i,g-1]+rng.normal(0,width,3)
            mean=base.copy()
            mean+=np.array([1,-.65,-.35])*(g-1)*(.013 if i not in [24,25] else .07)
            if i==6: mean+=np.array([1,-.75,-.25])*[-.025,.010,.018][g]
            if i==9: mean+=np.array([1,-.75,-.25])*[-.014,.000,.018][g]
            for r in range(3):
                p=np.maximum(.0005,mean+rng.normal(0,.009 if i<6 or i>23 else .005,3))
                phase_reps[i,g,r]=p/p.sum()
    return rows,all_reps,norm_reps,phase_reps


def _axis(fig,x,width,start,end,name,col,last):
    ax=axes(fig,(x,start,width,end-start),f'J | {name}')
    ax.set_ylim(end,start)
    ax.set_yticks([])
    for spine in ('top','right'): ax.spines[spine].set_visible(False)
    ax.spines['left'].set_linewidth(.58)
    ax.spines['bottom'].set_visible(last)
    ax.tick_params(axis='both',length=2.6*PT,width=.48,pad=2.6*PT,labelsize=17*PT)
    if col==0:
        ax.set_xlim(-.005,.105); ax.set_xticks([0,.05,.1]); ax.set_xticklabels(['0','0.05','0.1'])
    elif col==1:
        ax.set_xlim(-.37,.90); ax.set_xticks([0,.5]); ax.set_xticklabels(['0','+50%'])
        ax.axvline(0,lw=.45,ls=(0,(1.7,2.0)),color='#939393',zorder=0)
    else:
        ax.set_xlim(-.05,1.05); ax.set_xticks([0,.5,1]); ax.set_xticklabels(['0','0.5','1'])
    if not last:
        ax.tick_params(axis='x',bottom=False,labelbottom=False)
    else:
        ax.set_xlabel('Proportion',fontsize=17*PT,labelpad=1.1)
    return ax


def _bars(ax,ys,values,colors,height=4.55,offsets=(-4.9,0,4.9)):
    for j,(color,offset) in enumerate(zip(colors,offsets)):
        for i,y in enumerate(ys):
            rep=np.asarray(values[i,j]); mean=float(rep.mean()); spread=float(rep.std(ddof=1))
            ax.barh(y+offset,mean,height=height,color=color,edgecolor='none',zorder=1)
            ax.errorbar(mean,y+offset,xerr=spread,fmt='none',color='#333333',elinewidth=.40,capsize=.55,zorder=3)
            ax.scatter(rep,y+offset+np.array([-.52,.10,.46]),s=(3.4*PT)**2,
                       facecolor='#050505',edgecolor='none',zorder=4)


def _legend(fig,x,y,colors,labels,step=53,size=19):
    for j,(c,s) in enumerate(zip(colors,labels)):
        swatch(fig,x+j*step,y,c,s,size=size,width=12)


def draw_panel_j(fig):
    """Draw panel J on the full reference canvas; return axes and source metadata."""
    rows,all_reps,norm_reps,phase_reps=_demo_data()
    # Local key and reference significance grammar.
    for y,c,s in zip([909,928,947],BLUE,['WT','Het','KO']):
        swatch(fig,71,y,c,s,size=20,width=13)
    text(fig,121,889,'p<0.05',size=20)
    text(fig,134,921,'#',size=23,color='#ed3437',fontweight='bold')
    text(fig,160,934,'*',size=26,color='#ed3437',fontweight='bold')
    # Two fine brackets associate the red symbols with the genotype comparisons.
    for x,y0,y1 in [(130,908,926),(155,908,947)]:
        fig.add_artist(Line2D([x/W,x/W],[1-y0/H,1-y1/H],transform=fig.transFigure,lw=.48,color='#202020'))
        fig.add_artist(Line2D([(x-3)/W,x/W],[1-y0/H,1-y0/H],transform=fig.transFigure,lw=.48,color='#202020'))
        fig.add_artist(Line2D([(x-3)/W,x/W],[1-y1/H,1-y1/H],transform=fig.transFigure,lw=.48,color='#202020'))
    specs=[(240,200,'All nuclei'),(460,217,'Normalized to WT'),(728,182,'Cell Cycle'),
           (944,204,'G0/G1'),(1185,204,'S'),(1424,201,'G2M')]
    for x,width,title in specs:
        text(fig,x+width/2,918,title,size=28,ha='center')
    _legend(fig,260,947,BLUE,['WT','Het','KO'],step=60)
    _legend(fig,522,948,BLUE[1:],['Het','KO'],step=84)
    for x,c,s in zip([723,815,859],CYCLE,['G1/G0','S','G2M']):
        swatch(fig,x,949,c,s,size=18,width=12)
    for col in range(3):
        _legend(fig,[967,1206,1446][col],949,PHASE_COLORS[col],['WT','Het','KO'],step=60)
    for y in [1087,1247,1425]:
        fig.add_artist(Line2D([97/W,1600/W],[1-y/H,1-y/H],transform=fig.transFigure,
                             lw=.52,color='#858585',ls=(0,(3.5,3.5)),zorder=0))
    all_axes={}; row_at=0
    for gi,(group,start,end,names) in enumerate(GROUPS):
        centers=np.array([r['y'] for r in rows[row_at:row_at+len(names)]])
        select=slice(row_at,row_at+len(names))
        fig.add_artist(Rectangle((49/W,1-end/H),48/W,(end-start)/H,transform=fig.transFigure,
                                 facecolor='#d0d2d3',edgecolor='none'))
        text(fig,73,(start+end)/2,group,size=20,ha='center',rotation=90,linespacing=.9)
        for y,name in zip(centers,names):
            text(fig,227,y,name,size=17.7,ha='right')
        axs=[]
        for ci,(x,width,title) in enumerate(specs):
            ax=_axis(fig,x,width,start,end,title+' | '+group.replace('\n',' '),ci,gi==3)
            ax.set_yticks(centers); ax.set_yticklabels(['']*len(centers))
            ax.tick_params(axis='y',length=3.0*PT)
            axs.append(ax); all_axes[(gi,ci)]=ax
        _bars(axs[0],centers,all_reps[select],BLUE)
        _bars(axs[1],centers,norm_reps[select,1:,:],BLUE[1:],height=5.0,offsets=(-3.1,3.1))
        # Three narrow genotype bars share the cell-state colors; the very fine
        # subdivisions reproduce the source's sample-segment texture only.
        means=phase_reps[select].mean(axis=2)
        for ri,y in enumerate(centers):
            for g,offset in enumerate([-5.,0,5.]):
                left=0.
                for phase,color in enumerate(CYCLE):
                    value=float(means[ri,g,phase])
                    axs[2].barh(y+offset,value,left=left,height=5.,color=color,
                                edgecolor='#8a8584',linewidth=.13,zorder=1)
                    n=max(1,int(round(value*12)))
                    for inside in np.linspace(left,left+value,n+1)[1:-1]:
                        axs[2].plot([inside,inside],[y+offset-2.5,y+offset+2.5],color='#7f7f74',lw=.18,zorder=2)
                    left+=value
        for phase in range(3):
            _bars(axs[3+phase],centers,phase_reps[select,:,:,phase],PHASE_COLORS[phase])
        for ci,(_,_,title) in enumerate(specs):
            for row,symbol,x in ANNOTATIONS.get(title,[]):
                if row_at<=row<row_at+len(names):
                    axs[ci].text(x,rows[row]['y'],symbol,color='#ed3437',fontsize=21*PT,
                                 ha='left',va='center',fontweight='bold',clip_on=False,zorder=8)
        row_at+=len(names)
    # Direction arrows under the normalized column, outside the xlabel.
    text(fig,477,1525,'WT',size=19,ha='left')
    text(fig,668,1525,'Mut',size=19,ha='left')
    for x in [473,658]:
        fig.add_artist(Line2D([x/W,x/W],[1-1533/H,1-1519/H],transform=fig.transFigure,
                             color='#333333',lw=.8,marker='^',markevery=[1],markersize=5.0*PT,clip_on=False))
    source=BASE/'source_data'; source.mkdir(exist_ok=True)
    fields=['group','cell_type','genotype','replicate','all_nuclei_proportion','normalized_to_wt_delta','G0_G1','S','G2M','data_identity']
    with (source/'j_demo.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
        for i,row in enumerate(rows):
            for g,genotype in enumerate(['WT','Het','KO']):
                for r in range(3):
                    p=phase_reps[i,g,r]
                    writer.writerow({'group':row['group'],'cell_type':row['name'],'genotype':genotype,'replicate':r+1,
                        'all_nuclei_proportion':f'{all_reps[i,g,r]:.8f}',
                        'normalized_to_wt_delta':'' if g==0 else f'{norm_reps[i,g,r]:.8f}',
                        'G0_G1':f'{p[0]:.8f}','S':f'{p[1]:.8f}','G2M':f'{p[2]:.8f}',
                        'data_identity':'visual-estimate synthetic demonstration'})
    provenance={'panel':'J','numeric_source':'Visual estimates of the supplied reference plus fixed-seed illustrative replicates; original numerical data are not recovered.',
        'replicates':'Three illustrative points per genotype; not biological samples.',
        'uncertainty':'Horizontal whiskers show sample standard deviation of generated points for visual reconstruction only.',
        'normalization':'Normalized column values are independently specified visual estimates, not a calculated effect from All nuclei example values.',
        'statistics':'p<0.05, # and * are reference-transcribed design annotations; no tests were performed and they do not describe the generated values.',
        'cell_cycle_texture':'Thin subdivisions inside stacked phase segments are aesthetic guides, not additional sample counts.',
        'row_order':[r['name'] for r in rows],
        'annotations':[{ 'column':col,'row_index':i,'cell_type':rows[i]['name'],'symbol':s,'x_data':x,'y_reference_px':rows[i]['y']} for col,ann in ANNOTATIONS.items() for i,s,x in ann]}
    (source/'j_annotations.json').write_text(json.dumps(provenance,indent=2,ensure_ascii=False),encoding='utf-8')
    return {'axes':all_axes,'rows':rows,'all_replicates':all_reps,'normalized_replicates':norm_reps,'phase_replicates':phase_reps}


if __name__=='__main__':
    import matplotlib
    matplotlib.use('Agg')
    from layout import style,WIDTH_MM,HEIGHT_MM
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4),dpi=1629/(WIDTH_MM/25.4))
    draw_panel_j(fig)
    fig.savefig(BASE/'J_preview.png',dpi=1629/(WIDTH_MM/25.4))
    plt.close(fig)
