"""Panel J · 细胞亚群比例与周期分布
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 亚群、基因型、比例、标准化值与周期分组。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_J.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_j import (ANNOTATIONS, BASE, BLUE, CYCLE, GROUPS, H, Line2D, PHASE_COLORS, PT, Rectangle, W, _axis, _bars, _demo_data, _legend, csv, json, np, swatch, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_j.py · L113–207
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

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_j(fig)
    (letter, x, y) = ('J', 16, 885)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_J.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
