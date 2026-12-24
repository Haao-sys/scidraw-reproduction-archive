"""Panel e · 髓系亚群局部表达
默认使用模拟坐标和分数。真实数据可由 prepare_h5ad.py 接入。 仅供版式参考。
修改位置见 myeloid 的 detail_features 与亚群坐标。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_e.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (Normalize, ROOT, embedding_axes, get_palette, json, load_cells, make_demo_scores, mpl, np, panel_label, pd, save_demo_data, set_style)


# Fig1.py · L285–300
def plot_detail_features(fig,bounds,df,features,settings):
    x,y,w,h=bounds
    for i, feature in enumerate(features):
        sub=df[df.cluster == feature['cluster']]
        if sub.empty:
            sub=df
            caption=feature['label']
        else:
            caption=feature['label']+'\n'+feature['cluster']
        ax=embedding_axes(fig,[x+.04+i*w*.22,y,w*.20,h-.025],sub)
        draw_feature(ax,sub,feature['gene'],settings,settings.get('_global_vmax'),point_size=2.0)
        ax.set_title(caption,fontsize=5.9,fontstyle='italic',pad=2)
    cax=fig.add_axes([x+w*.956,y+h*.14,w*.024,h*.57])
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0,1),cmap='viridis'),cax=cax)
    cb.set_ticks([0,1]);cb.set_ticklabels(['low','high'])
    cb.ax.tick_params(length=0,pad=1,labelsize=5.4);cb.outline.set_visible(False)

# Fig1.py · L152–167
def draw_feature(ax, df, gene, settings, global_vmax=None, point_size=.66):
    if gene not in df or not np.isfinite(df[gene].to_numpy(float)).any():
        ax.text(.5,.5,'not available',transform=ax.transAxes,
                fontsize=5.2, ha='center', color='#777777')
        return None
    values = df[gene].to_numpy(float)
    valid = np.isfinite(values)
    if (values[valid] < 0).any():
        raise ValueError(f'{gene}: negative expression. Use nonnegative log-normalized data.')
    vmax = global_vmax if global_vmax is not None else np.quantile(values[valid], .99)
    vmax = max(float(vmax), .01)
    order = np.flatnonzero(valid)[np.argsort(values[valid], kind='stable')]
    sc = ax.scatter(df.umap1.iloc[order], df.umap2.iloc[order], c=values[order],
                    cmap='viridis', norm=Normalize(0,vmax), s=point_size,
                    linewidths=0, edgecolors='none', rasterized=True)
    return sc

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
    panel_label(fig,'e',.619,.535)
    plot_detail_features(fig,[.622,.436,.334,.076],data['myeloid'],style['myeloid']['detail_features'],settings)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_e.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
