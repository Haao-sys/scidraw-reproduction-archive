"""Panel I · GFP 纤维分割与长度
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 Images、Measurements、Samples、Charts 的 I 组。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_I.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_validation import (INK, hashlib, math, np, pd, row_label, significance, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_validation.py · L30–68
def micrographs(c):
    t=c.caption
    x, y = (1134, 1669)
    c.picture('organoid_icon',x,y,44,43)
    c.rich(1280,1692,t['I_merge'],['#777777','#008616','#09427F'],25)
    c.rich(1503,1692,t['I_gfp'],['#777777','#008616'],25)
    c.text(1655,1678,t['I_seg'],26,'center',bold=True)
    for i,g in enumerate(c.groups):
        tok=['ctrl','asd'][i]; y=[1713,1936][i]
        row_label(c,1141,y,33,212,g)
        for col,x,w in [('merge',1174,212),('gfp',1399,212)]:
            c.picture(f'I_{tok}_{col}',x,y,w,212)
            c.rect(x,y,w,212,stroke=1.5,z=5)
        slot=f'I_{tok}_seg'
        c.picture(slot,1625,y,55,212)
        # The reference places its scale outside the segmentation tile.
        # Render it only for the unaltered reference pixels and no new calibration.
        if i==1 and pd.isna(c.image_info.loc[slot].get('scale_um')) and hashlib.sha256(
                (c.root/c.files[slot]).read_bytes()).hexdigest()=='d12cd8707f4dd5fe75de63a4b3ad1d1b565e17648c1536c38a2130821919423d':
            c.line(1687,2142,1727,2142,thickness=1.8)
            c.text(1707,2128,'5 µm',18,'center')

# panels_validation.py · L88–148
def quantification(c):
    samples=c.tables['Samples']
    gmap=dict(zip(samples['sample'],samples.group))
    colors=dict(zip(samples['sample'],samples.color))
    # left, right, top, baseline, title y, y-label x, legend x, legend y
    layout={'I':(1847,2032,1733,2007,1695,1783,1804,2100),
            'J':(473,658,2260,2533,2216,415,443,2620),
            'K':(1174,1363,2260,2541,2216,1104,1133,2625),
            'L':(1864,2053,2260,2541,2216,1795,1826,2625)}
    all_data=c.tables['Measurements']
    for row in c.tables['Charts'].itertuples():
        if row.panel != 'I':
            continue
        p=row.panel; left,right,top,bot,ty,ylabel_x,lx,ly=layout[p]
        df=all_data[all_data.panel==p].copy()
        df['group']=df['sample'].map(gmap)
        step=float(row.tick_step)
        mean=df.groupby('group').value.mean()
        se=df.groupby('group').value.sem().fillna(0)
        high=max(float(df.value.max()),float((mean+se).max()))
        low=min(0,float(df.value.min()),float((mean-se).min()))
        stars=significance(row,df,gmap)
        ymax=max(float(row.axis_top),math.ceil(high*(1.09 if stars else 1.02)/step)*step)
        ymin=math.floor(low/step)*step
        fy=lambda v:bot-(v-ymin)/(ymax-ymin)*(bot-top)
        c.line(left,top,left,bot);c.line(left,bot,right,bot)
        for val in np.arange(ymin,ymax+step*.001,step):
            y=fy(val);c.line(left-11,y,left,y)
            c.text(left-15,y,f'{val:g}'.replace('-','−'),24,'right')
        c.text((left+right)/2,ty,row.title,26,'center')
        c.text(ylabel_x,(top+bot)/2,row.y_label,
               min(24,365/max(1,max(width(s,1) for s in str(row.y_label).splitlines()))),
               'center',rotation=90)
        centers=[left+52,left+131]
        for i,(group,xx) in enumerate(zip(c.groups,centers)):
            pts=df[df.group==group]
            c.line(xx,bot,xx,bot+13)
            c.text(xx+8,bot+22,group,25,'right','center',rotation=45,rotation_mode='anchor')
            if pts.empty:continue
            avg,sem=mean[group],se[group]
            c.rect(xx-26,min(fy(avg),fy(0)),52,abs(fy(avg)-fy(0)),
                   ['#D4D3D3','#808080' if p in ['I','J'] else '#D4D3D3'][i],stroke=1.65,z=2)
            c.line(xx,fy(avg-sem),xx,fy(avg+sem),thickness=1.7,z=5)
            for endpoint in [avg-sem,avg+sem]:
                c.line(xx-9,fy(endpoint),xx+9,fy(endpoint),thickness=1.7,z=5)
            jitter=(pts.jitter.to_numpy(dtype=float) if 'jitter' in pts
                    else np.full(len(pts),np.nan))
            rng=np.random.default_rng(500+i)
            jitter=np.where(np.isfinite(jitter),jitter,rng.uniform(-.27,.27,len(pts)))
            c.dots(xx+79*jitter, fy(pts.value.to_numpy()),8,pts['sample'].map(colors),
                   edge='#111111',stroke=1.5,z=6)
        if stars:
            y=max(top+6,min(top+30,fy(high)-12))
            c.line(centers[0],y,centers[1],y,thickness=1.6,z=6)
            c.text(np.mean(centers),y-11,stars,22,'center')
        for i,group in enumerate(c.groups):
            donors=samples[samples.group==group]
            for j,s in enumerate(donors.itertuples()):
                xx=lx+i*(126 if p=='I' else 116)
                yy=ly+j*min(29 if p=='I' else 26,65/max(1,len(donors)-1))
                c.dots([xx],[yy],12,[s.color],edge=INK,stroke=1.55)
                fs=min(24,99/max(1,width(s.sample,1)))
                c.text(xx+13,yy,s.sample,fs)

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    micrographs(c)
    quantification(c)
    (label, x, y) = ('I', 1092, 1692)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(1072/2068*fw, (1-2187/2698)*fh, 2090/2068*fw, (1-1635/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_I.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
