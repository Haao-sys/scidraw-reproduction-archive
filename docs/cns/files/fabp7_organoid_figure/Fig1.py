"""Rebuild the twelve-panel organoid figure from Figure_data.xlsx and images/."""
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import is_color_like

from canvas import Canvas
from panels_expression import schematic_a, embedding, deg_strip, matrix, overlap, enrichment
from panels_validation import workflow, micrographs, quantification

ROOT=Path(__file__).resolve().parent


def read_inputs(root):
    book=pd.read_excel(root/'Figure_data.xlsx',sheet_name=None,engine='openpyxl',keep_default_na=False)
    fields={
        'A_clusters':'cluster x y color', 'Cell_types':'cell_type display_name color',
        'B_UMAP':'UMAP1 UMAP2 cell_type', 'C_DEG':'cell_type gene log2FC label',
        'D_markers':'gene cell_type log2FC neglog10_FDR','F_overlap':'gene cell_type log2FC neglog10_FDR',
        'E_counts':'region count','G_GO':'term gene_ratio gene_count p_value',
        'Samples':'sample group color','Measurements':'panel sample value',
        'Charts':'panel title y_label axis_top tick_step p_value reference_stars reference_signature',
        'Images':'slot file','Captions':'item text'}
    for name,headers in fields.items():
        if name not in book:raise ValueError(f'缺少工作表 {name}')
        raw=book[name].replace('',np.nan)
        book[name]=raw.dropna(how='all').reset_index(drop=True)
        missing=set(headers.split())-set(raw.columns)
        if missing:raise ValueError(f'{name} 缺少列 {", ".join(sorted(missing))}')
        if book[name].empty:raise ValueError(f'{name} 没有数据')
    numeric={'A_clusters':['x','y'],'B_UMAP':['UMAP1','UMAP2'],
             'C_DEG':['log2FC','label','x_fraction'],'D_markers':['log2FC','neglog10_FDR'],
             'F_overlap':['log2FC','neglog10_FDR'],'G_GO':['gene_ratio','gene_count','p_value'],
             'Measurements':['value','jitter'],'Charts':['axis_top','tick_step','p_value'],'E_counts':['count']}
    for sheet,cols in numeric.items():
        df=book[sheet]
        for col in cols:
            if col not in df:continue
            values=pd.to_numeric(df[col],errors='raise')
            optional=col in ('x_fraction','jitter','label') or (sheet=='Charts' and col=='p_value')
            if (not optional and values.isna().any()) or not np.isfinite(values.dropna()).all():
                raise ValueError(f'{sheet}.{col} 包含空值或非有限数值')
            df[col]=values
    for name,key in [('Cell_types','cell_type'),('Samples','sample'),('Images','slot'),
                     ('Captions','item'),('E_counts','region'),('Charts','panel')]:
        if book[name][key].isna().any() or book[name][key].duplicated().any():
            raise ValueError(f'{name}.{key} 需要唯一且非空')
    for n in ['Samples','A_clusters','Cell_types']:
        if not book[n].color.map(is_color_like).all():raise ValueError(f'{n}.color 中有无效颜色')
    cats=set(book['Cell_types'].cell_type)
    for n in ['B_UMAP','C_DEG','D_markers','F_overlap']:
        missing=set(book[n].cell_type)-cats
        if missing:raise ValueError(f'{n} 中的类别 {missing} 未列于 Cell_types')
    for n in ['D_markers','F_overlap']:
        if (book[n].neglog10_FDR<0).any() or book[n].duplicated(['gene','cell_type']).any():
            raise ValueError(f'{n} 需要非负的 −log10(FDR)，每个基因与细胞类型组合限一行')
    go=book['G_GO']; counts=book['E_counts']['count']
    if not (go.p_value.between(0,1,inclusive='right').all() and go.gene_ratio.between(0,1).all() and (go.gene_count>0).all()):
        raise ValueError('G_GO 需要 0 < p_value ≤ 1、0 ≤ gene_ratio ≤ 1 和正的 gene_count')
    if (counts<0).any() or (counts%1!=0).any():raise ValueError('E_counts.count 需要非负整数')
    samples=book['Samples'];obs=book['Measurements'];chart=book['Charts']
    if samples.group.nunique()!=2 or samples.group.isna().any():raise ValueError('此双组模板需要 Samples 中的两个组')
    if set(obs['sample'])-set(samples['sample']):raise ValueError('Measurements 出现未登记的 sample')
    if set(chart.panel)!=set('IJKL') or set(obs.panel)!=set('IJKL'):raise ValueError('Charts 和 Measurements 需包含 I、J、K、L')
    if not ((chart.axis_top>0)&(chart.tick_step>0)).all():raise ValueError('Charts 的轴上限和步长需为正数')
    if not chart.p_value.dropna().between(0,1).all():raise ValueError('Charts.p_value 超出 [0,1]')
    if not book['C_DEG'].label.dropna().isin([0,1]).all():raise ValueError('C_DEG.label 取 0、1 或留空')
    for s,col,lo,hi in [('C_DEG','x_fraction',0,1),('Measurements','jitter',-.45,.45)]:
        if col in book[s] and not book[s][col].dropna().between(lo,hi).all():
            raise ValueError(f'{s}.{col} 应在 {lo} 到 {hi} 之间')
    book['Captions']['text']=book['Captions']['text'].fillna('')
    image_table=book['Images']
    for col in ('um_per_pixel','scale_um'):
        if col not in image_table:image_table[col]=np.nan
        image_table[col]=pd.to_numeric(image_table[col],errors='raise')
        if not (image_table[col].dropna()>0).all():raise ValueError(f'Images.{col} 需大于零')
    if (image_table.um_per_pixel.isna()!=image_table.scale_um.isna()).any():
        raise ValueError('Images 的 um_per_pixel 和 scale_um 需同时填写或同时留空')
    for r in book['Images'].itertuples():
        if not (root/r.file).is_file():raise FileNotFoundError(f'Images 中的 {r.slot} 无法找到 {r.file}')
    return book


def build_figure(root=ROOT):
    c=Canvas(root,read_inputs(Path(root)))
    schematic_a(c);embedding(c);deg_strip(c)
    matrix(c,'D');overlap(c);matrix(c,'F');enrichment(c)
    workflow(c);micrographs(c);quantification(c)
    for label,x,y in [('A',1,28),('B',465,25),('C',1208,25),('D',4,719),
                      ('E',6,1174),('F',433,1175),('G',7,1702),('H',689,1707),
                      ('I',1092,1692),('J',7,2182),('K',633,2183),('L',1347,2184)]:
        c.text(x,y,label,59)
    if c.caption.get('demo_note'):
        c.text(1200,701,c.caption['demo_note'],14,'right',color='#696969')
    return c.fig


def main():
    fig=build_figure()
    try:
        with TemporaryDirectory(prefix='.render_',dir=ROOT) as folder:
            with chdir(folder):
                fig.savefig('Fig1.pdf',dpi=350,metadata={'Title':'Organoid multi-panel figure'})
                fig.savefig('Fig1.svg',dpi=300)
                fig.savefig('Fig1.png',dpi=400,facecolor='white')
            for name in ('Fig1.pdf','Fig1.svg','Fig1.png'):
                (Path(folder)/name).replace(ROOT/name)
    finally:
        plt.close(fig)
    print('已更新 Fig1.pdf、Fig1.svg、Fig1.png。')


if __name__=='__main__':
    main()

