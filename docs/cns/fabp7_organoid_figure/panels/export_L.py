"""Panel L · SOX2 与 TBR1 共标
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 Images、Measurements、Samples、Charts 的 L 组。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_L.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_validation import (INK, math, np, row_label, significance, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_validation.py · L30–68
def micrographs(c):
    t=c.caption
    x, y = (1381, 2161)
    c.picture('organoid_icon',x,y,44,43)
    for panel,lx,mx,mw,zx,zw,cols in [
            ('K',673,707,230,947,119,['#EF1514','#757575','#03428D']),
            ('L',1391,1424,232,1665,93,['#DA00B2','#008600'])]:
        if panel != 'L':
            continue
        c.rich(mx+mw/2,2202,t[panel+'_channel'],cols,27)
        c.text(zx+zw/2,2202,t['zoom'],27,'center',bold=True)
        for i,g in enumerate(c.groups):
            tok=['ctrl','asd'][i]; y=[2218,2459][i]
            h=231
            row_label(c,lx,y,mx-lx,h,g)
            for slot,x,w in [('main',mx,mw),('zoom',zx,zw)]:
                c.picture(f'{panel}_{tok}_{slot}',x,y,w,h)
                c.rect(x,y,w,h,stroke=1.5,z=5)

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
        if row.panel != 'L':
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
    (label, x, y) = ('L', 1347, 2184)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(1315/2068*fw, (1-2710/2698)*fh, 2090/2068*fw, (1-2140/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_L.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
