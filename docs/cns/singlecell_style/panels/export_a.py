"""Panel a · 淋巴细胞分群与标记基因
默认使用模拟坐标和分数。真实数据可由 prepare_h5ad.py 接入。 仅供版式参考。
修改位置见 lymphoid 细胞表、标签、调色板和 features。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_a.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (Line2D, Normalize, ROOT, Rectangle, embedding_axes, get_palette, json, load_cells, make_demo_scores, mpl, np, panel_label, pd, save_demo_data, set_style)


# Fig1.py · L98–149
def plot_embedding(fig, bounds, df, spec, settings, palette):
    left, bottom, width, height = bounds
    scatter_bounds = [left+width*.25, bottom+.012, width*.50, height-.024]
    ax = embedding_axes(fig, scatter_bounds, df)
    rng = np.random.default_rng(31)
    indices = rng.permutation(len(df))
    cells = df.iloc[indices]
    ax.scatter(cells.umap1, cells.umap2,
               c=cells.cluster.map(palette), s=settings['point_size'],
               edgecolors='none', linewidths=0, rasterized=True)
    fig.canvas.draw()  # Aspect ratio adjusts the scatter rectangle before leaders.
    labels = {'left': [], 'right': []}
    center = float(df.umap1.median())
    demo = settings['data_mode'] == 'demo'
    for name, group in df.groupby('cluster', sort=False):
        anchor = group[['umap1', 'umap2']].median().to_numpy()
        annotation = spec.get('annotations' if demo else 'real_annotations', {}).get(name, {})
        if annotation.get('show', True) is False:
            continue
        side = annotation.get('side', 'left' if anchor[0] < center else 'right')
        labels[side].append((anchor, name, annotation))
    for side, items in labels.items():
        items.sort(key=lambda item: item[0][1], reverse=True)
        ys = np.linspace(bottom+height-.027, bottom+.029, len(items))
        for target_y, (anchor, name, annotation) in zip(ys, items):
            fx, fy = fig.transFigure.inverted().transform(ax.transData.transform(anchor))
            if side == 'left':
                end = left + width*.24
                elbow = min(fx-.010, left+width*.30)
                tx, ha = left+.002, 'left'
            else:
                end = left+width*.76
                elbow = max(fx+.010, left+width*.70)
                tx, ha = left+width-.002, 'right'
            fig.add_artist(Line2D([fx, elbow, end], [fy, target_y, target_y],
                           transform=fig.transFigure, color=palette[name],
                           linewidth=.65, zorder=3))
            title = annotation.get('title', name)
            # Split long descriptions to preserve the tight two-column layout.
            if len(title) > 24 and ' (' in title:
                title = title.replace(' (', '\n(')
            title = title.replace('⁺', '$^+$').replace('⁻', '$^-$')
            title = title.replace('T_REG', r'$T_{\mathrm{REG}}$').replace('T_RM', r'$T_{\mathrm{RM}}$')
            fig.text(tx, target_y+.002, title, ha=ha, va='bottom', fontsize=5.8,
                     linespacing=1.0, zorder=4)
            if annotation.get('markers'):
                fig.text(tx, target_y-.002, annotation['markers'], ha=ha,
                         va='top', fontsize=4.65, fontstyle='italic', zorder=4)
    ax.annotate('', xy=(.95,.025), xytext=(.85,.025), xycoords='axes fraction',
                arrowprops={'arrowstyle': '->', 'lw': .65, 'color':'black'})
    ax.annotate('', xy=(.85,.12), xytext=(.85,.025), xycoords='axes fraction',
                arrowprops={'arrowstyle': '->', 'lw': .65, 'color':'black'})

# Fig1.py · L170–184
def plot_feature_strip(fig, bounds, df, features, settings):
    x,y,w,h = bounds
    fig.add_artist(Rectangle((x,y),w,h,transform=fig.transFigure, fill=False,
                             edgecolor='#AAAAAA',linewidth=.45))
    step = w*.176
    for i, feature in enumerate(features):
        ax = embedding_axes(fig, [x+.008+i*step,y+.010,step-.008,h-.037],df)
        draw_feature(ax,df,feature['gene'],settings,settings.get('_global_vmax'))
        fig.text(x+.008+i*step+(step-.008)/2,y+h-.010,feature['label'],
                 fontsize=6.8,fontstyle='italic',ha='center',va='top')
    cax = fig.add_axes([x+w*.906, y+h*.22, w*.024, h*.54])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0,1),cmap='viridis'),cax=cax)
    cb.set_ticks([0,1]); cb.set_ticklabels(['low','high'])
    cb.ax.tick_params(length=0,pad=2,labelsize=5.8)
    cb.outline.set_visible(False)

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
    panel_label(fig,'a',.010,.994)
    plot_embedding(fig,[.010,.712,.584,.272],data['lymphoid'],style['lymphoid'],settings,lp)
    plot_feature_strip(fig,[.010,.558,.584,.131],data['lymphoid'],style['lymphoid']['features'],settings)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_a.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
