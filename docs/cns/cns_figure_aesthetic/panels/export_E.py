"""Panel E · 配对样本组成与临床注释
数值为模拟示例，图中 p、q 标注只展示排版。 仅供版式参考。
修改位置见 e_composition_data() 中的组成与分层轨道。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_E.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from figure_layout import (BANDS, FancyArrowPatch, H, LINEAGE, LOGICAL_DPI, LinearSegmentedColormap, Rectangle, SIZE, TREATMENTS, W, apply_style, axes, band, e_composition_data, label, legend_square, np, panel, pd, style_axis)


# figure_layout.py · L234–313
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

def build_panel():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig, 'E', 22, 274)
    e,_=e_composition_data(); e=e.rename(columns={'time':'timepoint'})
    draw_e(fig, e)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_E.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
