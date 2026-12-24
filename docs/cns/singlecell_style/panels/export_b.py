"""Panel b · 淋巴细胞亚群组成
默认使用模拟坐标和分数。真实数据可由 prepare_h5ad.py 接入。 仅供版式参考。
修改位置见 lymphoid 的样本分组和各簇比例。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_b.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (ROOT, Rectangle, get_palette, json, load_cells, make_demo_scores, np, panel_label, pd, save_demo_data, set_style)


# Fig1.py · L196–225
def plot_abundance(fig, bounds, df, order, palette, groups, out_path):
    x,y,w,h = bounds
    per_sample, means = sample_proportions(df, order, groups)
    per_sample.to_csv(out_path)
    means.to_csv(out_path.with_name(out_path.stem+'_group_means.csv'))
    ax = fig.add_axes([x+.042,y,w*.47,h])
    bottoms = np.zeros(len(groups))
    for name in reversed(order):
        values = means[name].fillna(0).to_numpy()
        ax.bar(np.arange(len(groups)),values,bottom=bottoms,width=.90,
               color=palette[name],edgecolor='#7C7C7C',linewidth=.35)
        bottoms += values
    ax.set(ylim=(0,100),xlim=(-.53,len(groups)-.47),
           xticks=np.arange(len(groups)),xticklabels=groups,yticks=[0,25,50,75,100])
    ax.set_ylabel('proportion (%)',labelpad=3)
    for i, group in enumerate(groups):
        if means.loc[group].isna().all():
            ax.text(i,50,'no cells',ha='center',va='center',rotation=90,
                    color='#888888',fontsize=5)
    ax.spines[['top','right','bottom']].set_visible(False)
    ax.spines['left'].set_color('#777777')
    ax.tick_params(axis='x',length=0,pad=2)
    ax.tick_params(axis='y',length=0,pad=1)
    la = fig.add_axes([x+w*.66,y,w*.34,h]);la.set_axis_off()
    n = len(order)
    for i,name in enumerate(order):
        yy = 1-(i+.5)/n
        la.add_patch(Rectangle((0,yy-.40/n),.18,.80/n,transform=la.transAxes,
                              color=palette[name],ec='#888888',lw=.35))
        la.text(.235,yy,name,transform=la.transAxes,va='center',fontsize=6.1)

# Fig1.py · L187–193
def sample_proportions(df, order, groups):
    counts = pd.crosstab([df.sample_id, df.group], df.cluster).reindex(columns=order,fill_value=0)
    totals = counts.sum(axis=1)
    proportions = counts.div(totals,axis=0)*100
    # Give each biological sample equal weight, regardless of captured cell count.
    means = proportions.groupby(level='group').mean().reindex(groups)
    return proportions, means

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
    panel_label(fig,'b',.619,.994)
    plot_abundance(fig,[.622,.725,.360,.247],data['lymphoid'],lo,lp,groups,data_dir/'lymphoid_proportions.csv')
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_b.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
