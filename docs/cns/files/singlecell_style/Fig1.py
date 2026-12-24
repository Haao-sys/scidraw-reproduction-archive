"""Reference-inspired single-cell style study. Default data are entirely simulated.

Run from this folder with Python. For measured data, edit settings.json after
using prepare_h5ad.py. Embedding coordinates are preserved; no inference occurs.
All expression maps use a shared normalized display scale, independently per
gene unless expression_scale='global'. Marker annotations are illustrative.
"""
from pathlib import Path
import json
import os
import re

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from singlecell_data import save_demo_data

ROOT = Path(__file__).resolve().parent


def set_style():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'font.size': 6.1, 'axes.labelsize': 6.3, 'axes.titlesize': 6.7,
        'xtick.labelsize': 6.0, 'ytick.labelsize': 6.0,
        'axes.linewidth': .45, 'xtick.major.width': .45,
        'ytick.major.width': .45, 'xtick.major.size': 2,
        'ytick.major.size': 2, 'legend.frameon': False,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    })


def natural_key(value):
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r'(\d+)', str(value))]


def load_cells(folder, lineage):
    df = pd.read_csv(folder / f'cells_{lineage}.csv', dtype={
        'cell_id': str, 'cluster': str, 'group': str, 'sample_id': str})
    required = ['cell_id', 'umap1', 'umap2', 'cluster', 'group', 'sample_id']
    absent = set(required) - set(df.columns)
    if absent:
        raise ValueError(f'{lineage}: missing columns {sorted(absent)}')
    if df.empty or df[required].isna().any().any():
        raise ValueError(f'{lineage}: empty data or missing required metadata')
    if any(df[c].str.strip().eq('').any() for c in ['cell_id','cluster','group','sample_id']):
        raise ValueError(f'{lineage}: blank identifiers or metadata')
    if not np.isfinite(df[['umap1', 'umap2']].to_numpy(float)).all():
        raise ValueError(f'{lineage}: embedding must contain finite numbers')
    if df.cell_id.duplicated().any():
        raise ValueError(f'{lineage}: duplicate cell_id')
    if (df.groupby('sample_id').group.nunique() > 1).any():
        raise ValueError(f'{lineage}: each sample_id must belong to one group')
    return df


def get_palette(df, spec):
    order = sorted(df.cluster.unique(), key=natural_key)
    if len(order) > len(spec['colors']):
        raise ValueError('More clusters than palette colors: extend style.json colors.')
    # Preserve the reference colors when only a subset of reference IDs exists.
    palette = {}
    for i, name in enumerate(order):
        match = re.fullmatch(re.escape(spec['prefix']) + r'(\d+)', name)
        idx = int(match.group(1)) if match else i
        if idx >= len(spec['colors']):
            idx = i
        palette[name] = spec['colors'][idx]
    return order, palette


def embedding_limits(df):
    xy = df[['umap1', 'umap2']].to_numpy()
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    center = (lo + hi) / 2
    radius = max(hi - lo) / 2 * 1.04
    return center[0]-radius, center[0]+radius, center[1]-radius, center[1]+radius


def embedding_axes(fig, bounds, df):
    ax = fig.add_axes(bounds)
    x0, x1, y0, y1 = embedding_limits(df)
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect='equal')
    ax.set_axis_off()
    return ax


def panel_label(fig, letter, x, y):
    fig.text(x, y, letter, fontsize=12, va='top', ha='left')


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


def sample_proportions(df, order, groups):
    counts = pd.crosstab([df.sample_id, df.group], df.cluster).reindex(columns=order,fill_value=0)
    totals = counts.sum(axis=1)
    proportions = counts.div(totals,axis=0)*100
    # Give each biological sample equal weight, regardless of captured cell count.
    means = proportions.groupby(level='group').mean().reindex(groups)
    return proportions, means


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


def make_demo_scores():
    rng = np.random.default_rng(82)
    rows = []
    for lineage, clusters in [('lymphoid',['lyC0','lyC3']),
                               ('myeloid',['myC7','myC8','myC12'])]:
        for signature in ['Signature A','Signature B']:
            for j, cluster in enumerate(clusters):
                direction = 1 if j%2 == 0 else -1
                for group in ['sc','om']:
                    mean = direction*(1.4 if group == 'om' else -1.4)
                    for k in range(8):
                        rows.append({'lineage':lineage,'signature':signature,'cluster':cluster,
                                     'group':group,'sample_id':f'{group}_{k+1:02d}',
                                     'score':float(rng.normal(mean,.85))})
    return pd.DataFrame(rows)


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


def main():
    os.chdir(ROOT)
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
    panel_label(fig,'a',.010,.994); panel_label(fig,'b',.619,.994)
    panel_label(fig,'c',.619,.682); panel_label(fig,'d',.010,.535)
    panel_label(fig,'e',.619,.535); panel_label(fig,'f',.619,.427)
    panel_label(fig,'g',.619,.153)
    plot_embedding(fig,[.010,.712,.584,.272],data['lymphoid'],style['lymphoid'],settings,lp)
    plot_feature_strip(fig,[.010,.558,.584,.131],data['lymphoid'],style['lymphoid']['features'],settings)
    plot_abundance(fig,[.622,.725,.360,.247],data['lymphoid'],lo,lp,groups,data_dir/'lymphoid_proportions.csv')
    plot_scores(fig,[.622,.580,.360,.088],scores,'lymphoid',lp,score_groups)
    plot_embedding(fig,[.010,.174,.584,.343],data['myeloid'],style['myeloid'],settings,mp)
    plot_feature_strip(fig,[.010,.022,.584,.131],data['myeloid'],style['myeloid']['features'],settings)
    plot_detail_features(fig,[.622,.436,.334,.076],data['myeloid'],style['myeloid']['detail_features'],settings)
    plot_abundance(fig,[.622,.187,.360,.229],data['myeloid'],mo,mp,groups,data_dir/'myeloid_proportions.csv')
    plot_scores(fig,[.622,.036,.360,.092],scores,'myeloid',mp,score_groups)
    note=('SIMULATED DATA · style demonstration · n = 8 synthetic samples/group'
          if settings['data_mode']=='demo' else 'Existing embedding · per-sample mean proportions')
    fig.text(.010,.006,note,fontsize=4.9,color='#777777',ha='left',va='bottom')
    fig.savefig('Fig1.pdf',dpi=settings['dpi'])
    fig.savefig('Fig1.svg',dpi=settings['dpi'])
    fig.savefig('Fig1.png',dpi=settings['dpi'])
    fig.savefig('Fig1_preview.png',dpi=210)
    fig.savefig('Fig1.tiff',dpi=settings['dpi'],pil_kwargs={'compression':'tiff_lzw'})
    audit={'data_mode':settings['data_mode'],'size_mm':[settings['figure_width_mm'],settings['figure_height_mm']],
           'dpi':settings['dpi'],'expression_scale':settings['expression_scale'],
           'proportion_method':'mean of per-sample within-lineage percentages; samples weighted equally',
           'score_statistics':'no tests or p-values; demo values are simulated sample-level scores',
           'embedding':'synthetic 2D coordinates, not computed UMAP' if settings['data_mode']=='demo' else 'input coordinates unchanged',
           'n_cells':{k:len(v) for k,v in data.items()},
           'n_samples':{k:int(v.sample_id.nunique()) for k,v in data.items()},
           'missing_features':{k:[f['gene'] for f in style[k]['features'] if f['gene'] not in v or v[f['gene']].isna().all()] for k,v in data.items()}}
    (ROOT/'figure_manifest.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False,indent=2))
    return fig


if __name__=='__main__':
    main()
