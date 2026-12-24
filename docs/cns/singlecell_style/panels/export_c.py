"""Panel c · 淋巴细胞功能评分
默认使用模拟坐标和分数。真实数据可由 prepare_h5ad.py 接入。 仅供版式参考。
修改位置见 lymphoid 的 signature、cluster、group 和 score。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_c.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (ROOT, gaussian_kde, get_palette, json, load_cells, make_demo_scores, np, panel_label, pd, save_demo_data, set_style)


# Fig1.py · L245–282
def plot_scores(fig, bounds, scores, lineage, palette, score_groups):
    x,y,w,h = bounds
    if scores is None or scores[scores.lineage == lineage].empty:
        ax=fig.add_axes([x+.045,y,w-.045,h]);ax.set_axis_off()
        ax.text(.5,.5,'Sample-level score panel\nProvide a score CSV to enable',
                fontsize=6.2,ha='center',va='center',color='#888888')
        return
    selected=scores[scores.lineage == lineage]
    signatures=list(selected.signature.unique())[:2]
    for k, signature in enumerate(signatures):
        subset=selected[selected.signature == signature]
        clusters=[c for c in subset.cluster.unique() if c in palette]
        ax=fig.add_axes([x+.042+k*(w*.50),y,w*.405,h])
        for j, cluster in enumerate(clusters):
            for gi, group in enumerate(score_groups):
                values=subset.loc[(subset.cluster == cluster)&(subset.group == group),'score'].dropna()
                if len(values) < 2 or values.nunique() < 2:
                    continue
                vals=values.to_numpy()
                kde=gaussian_kde(vals,bw_method=.55)
                padding=float(np.std(vals,ddof=1)*1.05)
                yy=np.linspace(vals.min()-padding,vals.max()+padding,100)
                density=kde(yy)
                density[[0,-1]]=0
                halfwidth=density/density.max()*.42
                pos=j*2+gi
                ax.fill_betweenx(yy,pos-halfwidth,pos+halfwidth,color=palette[cluster],
                                 edgecolor='#777777',linewidth=.4,alpha=.9)
            if j:
                ax.axvline(j*2-.5,color='#999999',ls=(0,(2,2)),lw=.4)
            ax.text(j*2+.5,1.015,cluster,ha='center',transform=ax.get_xaxis_transform(),fontsize=6.0)
        ticks=np.arange(2*len(clusters))
        ax.set(xticks=ticks,xticklabels=score_groups*len(clusters),
               xlim=(-.65,2*len(clusters)-.35))
        ax.tick_params(axis='x',pad=1,length=2)
        for spine in ax.spines.values():spine.set_color('#999999')
        if k==0:ax.set_ylabel('score (a.u.)',labelpad=3)
        ax.set_title(signature,fontsize=5.5,pad=13,color='#666666')

def build_panel():
    set_style()
    settings=json.loads((ROOT/'settings.json').read_text(encoding='utf-8-sig'))
    style=json.loads((ROOT/'style.json').read_text(encoding='utf-8-sig'))
    if settings.get('expression_scale') not in {'per_gene_p99','global'}:
        raise ValueError('expression_scale must be per_gene_p99 or global.')
    score_groups=settings.get('score_groups',['sc','om'])
    if len(score_groups)!=2 or len(set(score_groups))!=2:
        raise ValueError('score_groups must contain two different group labels.')
    data_dir=(ROOT/settings['data_dir']).resolve()
    if settings['data_mode']=='demo':
        if not data_dir.is_relative_to(ROOT):
            raise ValueError('Demo output directory must remain inside this project.')
        if (data_dir/'real_manifest.json').exists():
            raise ValueError('This directory contains real-data exports; choose a separate demo directory.')
        save_demo_data(data_dir)
        scores=make_demo_scores()
        scores.to_csv(data_dir/'demo_scores.csv',index=False)
    elif settings['data_mode']=='csv':
        scores=pd.read_csv(ROOT/settings['score_file'],dtype={
            c:str for c in ['lineage','signature','cluster','group','sample_id']}) if settings.get('score_file') else None
        if scores is not None:
            required={'lineage','signature','cluster','group','sample_id','score'}
            if not required.issubset(scores.columns):raise ValueError('Score CSV columns are incomplete.')
            if scores[list(required)].isna().any().any():raise ValueError('Score CSV has missing metadata or values.')
            if any(scores[c].str.strip().eq('').any() for c in required-{'score'}):
                raise ValueError('Score CSV has blank metadata.')
            if (scores.groupby('sample_id').group.nunique()>1).any():
                raise ValueError('A score sample_id belongs to multiple groups.')
            if scores.duplicated(['lineage','signature','cluster','sample_id']).any():
                raise ValueError('Scores must have one observation per sample and comparison.')
            if not np.isfinite(scores.score.to_numpy(float)).all():raise ValueError('Scores must be finite.')
    else:raise ValueError('data_mode must be demo or csv.')
    data={name:load_cells(data_dir,name) for name in ['lymphoid','myeloid']}
    if set(data['lymphoid'].cell_id)&set(data['myeloid'].cell_id):
        raise ValueError('A cell_id appears in both lineage CSVs.')
    metadata=pd.concat([df[['sample_id','group']] for df in data.values()])
    if (metadata.groupby('sample_id').group.nunique()>1).any():
        raise ValueError('A sample_id belongs to different groups across lineages.')
    if scores is not None:
        if not set(scores.lineage).issubset(data):raise ValueError('Unknown lineage in score CSV.')
        combined=pd.concat([metadata,scores[['sample_id','group']]])
        if (combined.groupby('sample_id').group.nunique()>1).any():
            raise ValueError('Score and cell metadata assign different groups to a sample_id.')
        for name,df in data.items():
            if not set(scores.loc[scores.lineage==name,'cluster']).issubset(set(df.cluster)):
                raise ValueError(f'{name}: score CSV references unknown clusters.')
    observed=set().union(*(set(df.group) for df in data.values()))
    groups=[g for g in settings['group_order'] if g in observed]
    groups+=sorted(observed-set(groups))
    if not groups:raise ValueError('No groups present.')
    if settings.get('expression_scale')=='global':
        values=[]
        for lineage,df in data.items():
            for f in style[lineage]['features']+style[lineage].get('detail_features',[]):
                if f['gene'] in df: values.extend(df[f['gene']].dropna().to_numpy())
        settings['_global_vmax']=float(np.quantile(values,.99)) if values else 1.
    fig=plt.figure(figsize=(settings['figure_width_mm']/25.4,settings['figure_height_mm']/25.4))
    lo,lp=get_palette(data['lymphoid'],style['lymphoid'])
    mo,mp=get_palette(data['myeloid'],style['myeloid'])
    panel_label(fig,'c',.619,.682)
    plot_scores(fig,[.622,.580,.360,.088],scores,'lymphoid',lp,score_groups)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_c.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
