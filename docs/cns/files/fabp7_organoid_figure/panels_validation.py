"""H–L. Replaceable image slots, per-sample observations and paired summaries."""
import hashlib
import json
import math
import numpy as np
import pandas as pd
from canvas import INK, width


def workflow(c):
    t=c.caption
    c.text(805,1752,t['H_ctrl'],24,'center')
    c.text(984,1752,t['H_asd'],24,'center')
    c.picture('H_ctrl',727,1791,152,91);c.picture('H_asd',904,1791,151,91)
    c.arrow(890,1870,890,1914,16)
    c.text(891,1931,t['H_org'],25,'center')
    c.picture('H_flask',700,1950,107,67)
    c.text(809,1981,t['H_step'],24)
    c.arrow(890,2013,890,2058,15)
    c.picture('H_org_ctrl',783,2043,97,54);c.picture('H_org_asd',915,2041,101,57)
    c.text(897,2119,t['H_end'],25,'center')


def row_label(c, x,y,w,h,name):
    c.rect(x,y,w,h,'white',stroke=1.7)
    fs=min(27,(h-12)/max(1,width(name,1)))
    c.text(x+w/2,y+h/2,name,fs,'center',rotation=90)


def micrographs(c):
    t=c.caption
    for x,y in [(1134,1669),(40,2157),(672,2157),(1381,2161)]:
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
    c.rich(24,2427,t['J_channel'],['#777777','#F0000A'],28,vertical=True)
    for tok,g,x,w in [('ctrl',c.groups[0],44,168),('asd',c.groups[1],226,166)]:
        c.rect(x,2210,w,42,'white')
        c.text(x+w/2,2232,g,min(28,(w-6)/max(1,width(g,1))),'center')
        c.picture(f'J_{tok}',x,2252,w,429)
        c.rect(x,2252,w,430,stroke=1.6,z=5)
    for panel,lx,mx,mw,zx,zw,cols in [
            ('K',673,707,230,947,119,['#EF1514','#757575','#03428D']),
            ('L',1391,1424,232,1665,93,['#DA00B2','#008600'])]:
        c.rich(mx+mw/2,2202,t[panel+'_channel'],cols,27)
        c.text(zx+zw/2,2202,t['zoom'],27,'center',bold=True)
        for i,g in enumerate(c.groups):
            tok=['ctrl','asd'][i]; y=[2218,2459][i]
            h=231
            row_label(c,lx,y,mx-lx,h,g)
            for slot,x,w in [('main',mx,mw),('zoom',zx,zw)]:
                c.picture(f'{panel}_{tok}_{slot}',x,y,w,h)
                c.rect(x,y,w,h,stroke=1.5,z=5)


def signature(df):
    rows=sorted([[str(r.sample),round(float(r.value),6)] for r in df.itertuples()])
    return hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()[:16]


def significance(row,data,group_map):
    if pd.notna(row.p_value):
        p=float(row.p_value)
        return next((s for threshold,s in [(0.0001,'****'),(.001,'***'),(.01,'**'),(.05,'*')]
                     if p<=threshold),'ns')
    original={'IMR904':'CTRL','NC1B-3':'CTRL','NC3-1':'CTRL',
              'ASD1-4':'ASD','ASD2-3':'ASD','ASD3-28':'ASD'}
    if signature(data)==str(row.reference_signature) and group_map==original:
        return str(row.reference_stars) if pd.notna(row.reference_stars) else ''
    return ''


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

