"""A–G. All positions are expressed on the fixed reference canvas."""
import numpy as np
from matplotlib import colors as mc
from matplotlib.ticker import MaxNLocator
from canvas import INK, width

D_MAP = mc.LinearSegmentedColormap.from_list('D log2FC',
    ['#192B75','#615FA6','#817DB7','#A39CC9','#C1BCDB','#E4E0EE','#FFFFFF',
     '#FFDDD8','#FFC1B4','#F79D91','#E7796E','#D35A50','#BC0C31'], N=256)
F_MAP = mc.LinearSegmentedColormap.from_list('F log2FC',
    ['#003D86','#4765AB','#7084BD','#96A0CC','#BABCDD','#D8DCF0','#FFFFFF',
     '#FFE9DF','#FFD1B7','#FFB891','#FF9D6B','#FF7C45','#FF571E'], N=256)
GO_MAP = mc.LinearSegmentedColormap.from_list('enrichment',
    ['#490950','#493B7D','#235F88','#007A8A','#009479','#39B66B','#A6CC2C','#FFE000'])


def schematic_a(c):
    t=c.caption
    c.text(238,30,t['A_title'],25,'center')
    c.text(148,67,t['A_ctrl'],25,'center')
    c.text(348,67,t['A_kd'],25,'center')
    c.picture('A_ctrl',78,79,134,104)
    c.picture('A_kd',277,78,133,105)
    for x in (151,356):
        c.arrow(x,182,x,213,17)
        c.arrow(x,271,x,303,17)
    c.text(248,240,t['A_pool'],24,'center')
    c.text(263,298,t['A_diss'],25,'center')
    c.text(28,345,t['A_single'],24)
    c.picture('A_tube1',152,307,45,96)
    c.picture('A_tube2',327,306,45,97)
    c.picture('A_chip',96,375,318,102)
    c.arrow(243,316,243,408,11)
    c.rect(111,480,273,180,stroke=3)
    dat=c.tables['A_clusters']
    c.dots(111+273*dat.x,660-180*dat.y,6.2,dat.color,stroke=.4,edge='#555555')


def embedding(c):
    d=c.tables['B_UMAP']
    x=d.UMAP1.to_numpy(); y=d.UMAP2.to_numpy()
    # Isotropic scaling retains the geometry of the user's embedding.
    scale=min(412/max(np.ptp(x),1e-12),411/max(np.ptp(y),1e-12))
    xx=799+(x-(x.max()+x.min())/2)*scale
    yy=273-(y-(y.max()+y.min())/2)*scale
    c.dots(xx,yy,4.5,d.cell_type.map(c.palette),raster=True)
    # Label slots follow the original clockwise perimeter. Anchors follow new data.
    slots=[(978,139,'left',1015,152),(1000,428,'left',990,425),
           (1000,278,'left',997,279),(766,76,'center',710,93),
           (482,197,'left',568,209),(940,510,'center',770,492)]
    if len(c.types)>6:
        slots=[(1010,95+350*i/max(len(c.types)-1,1),'left',1006,95+350*i/max(len(c.types)-1,1))
               for i in range(len(c.types))]
    for col,(tx,ty,ha,lx,ly) in zip(c.types,slots):
        mask=(d.cell_type==col).to_numpy()
        if not mask.any():continue
        mx,my=np.median(xx[mask]),np.median(yy[mask])
        c.line(mx,my,lx,ly,thickness=1.3,z=5)
        c.dots([mx],[my],6,[INK],z=5)
        c.text(tx,ty,c.names[col],min(28,370/max(width(c.names[col],1),1)),ha)
    c.arrow(594,484,625,484,5.5);c.arrow(594,484,594,453,5.5)
    c.text(614,495,'UMAP 1',10,'center')
    c.text(586,465,'UMAP 2',10,'center',rotation=90)
    c.text(493,556,'CellType:',22)
    # Share the six colours and labels with the remaining cell-type panels.
    order=[0,1,2,4,3,5] if len(c.types)==6 else list(range(len(c.types)))
    x,y=501,602
    fs=min(21,21*6/max(6,len(order)))
    for i in order:
        k=c.types[i]; label=c.names[k]
        w=width(label,fs)+37
        if x+w>1195 and x>501:x,y=501,y+39
        c.dots([x],[y],17,[c.palette[k]])
        c.text(x+16,y+1,label,fs)
        x+=w


def separated(values, low, high, gap):
    """Separate gene labels within a column without changing their order."""
    if not len(values): return []
    gap=min(gap,(high-low)/max(1,len(values)-1))
    y=np.clip(np.array(values,dtype=float),low,high)
    for j in range(1,len(y)):y[j]=max(y[j],y[j-1]+gap)
    y[-1]=min(y[-1],high)
    for j in range(len(y)-2,-1,-1):y[j]=min(y[j],y[j+1]-gap)
    return y


def deg_strip(c):
    df=c.tables['C_DEG']
    c.text(1626,41,c.caption['C_title'],27,'center')
    c.text(1275,84,'Log2FC',18,'center')
    xaxis=1289; top,bottom=100,678
    ymax=max(4.5,float(df.log2FC.max())+.20)
    ymin=min(-5.4,float(df.log2FC.min())-.14)
    fy=lambda v:top+(ymax-v)/(ymax-ymin)*(bottom-top)
    c.line(xaxis,top,xaxis,bottom)
    ticks=[-5,-2.5,0,2.5] if -5.65<ymin and ymax<4.8 else MaxNLocator(nbins=5).tick_values(ymin,ymax)
    for tick in ticks:
        if ymin<=tick<=ymax:
            yy=fy(tick);c.line(xaxis-6,yy,xaxis,yy)
            c.text(xaxis-12,yy,f'{tick:.1f}'.replace('-','−'),18,'right')
    dx=648/len(c.types)
    band_y=fy(0)
    close_to_zero=(np.abs(df.log2FC)*((bottom-top)/(ymax-ymin))<28).any()
    if close_to_zero:band_y=83
    band_half=14 if close_to_zero else 25
    for i,k in enumerate(c.types):
        data=df[df.cell_type==k].reset_index(drop=True)
        x=1316+i*dx; w=dx*.865
        if len(data):
            y=fy(data.log2FC.to_numpy())
            c.rect(x,max(top,min(y)-8),w,min(bottom,max(y)+10)-max(top,min(y)-8),
                   '#E8E5E5','none',0,z=1)
            fr=data.x_fraction.to_numpy() if 'x_fraction' in data else np.full(len(data),np.nan)
            rng=np.random.default_rng(168+i)
            fr=np.where(np.isfinite(fr),fr,rng.uniform(.045,.955,len(data)))
            xx=x+fr*w
            dot_colors=np.where(data.log2FC>=0,'#FA8475','#438BA5')
            c.dots(xx,y,7.75,dot_colors,edge='none')
            use=data.label.fillna(0).astype(bool).to_numpy()
            for positive in (True,False):
                ids=np.flatnonzero(use & ((data.log2FC>=0).to_numpy()==positive))
                ids=ids[np.argsort(y[ids])]
                if not len(ids):continue
                lo=top+9 if positive or close_to_zero else band_y+band_half+12
                hi=(band_y-band_half-9) if positive and not close_to_zero else bottom-10
                yl=separated(y[ids]-13,lo,hi,17.2)
                for j,yy in zip(ids,yl):
                    gene=str(data.gene.iloc[j])
                    fs=min(17.5,(w+4)/max(.1,width(gene,1,italic=True)))
                    half=width(gene,fs,italic=True)/2
                    tx=np.clip(xx[j],x+half-1,x+w-half+1)
                    c.text(tx,yy,gene,fs,'center',italic=True)
        c.rect(x,band_y-band_half,w,band_half*2,c.palette[k],stroke=1.8,z=5)
        fs=min(24,(w-7)/max(.1,width(k,1,italic=True)))
        c.text(x+w/2,band_y,k,fs,'center',italic=True)


def matrix(c, panel):
    first=panel=='D'
    d=c.tables['D_markers' if first else 'F_overlap']
    genes=list(d.gene.drop_duplicates()); cats=c.types[::-1] if first else c.types
    x0,x1=(164,1836) if first else (577,1897)
    y0,y1=(745,1006) if first else (1224,1522)
    xx=np.linspace(x0,x1,len(genes)) if len(genes)>1 else np.array([(x0+x1)/2])
    yy=np.linspace(y0,y1,len(cats))
    xmap=dict(zip(genes,xx));ymap=dict(zip(cats,yy))
    xline=(152,1868) if first else (565,1910)
    for name,y in zip(cats,yy):
        c.line(xline[0],y,xline[1],y,'#AAA8A8',3.4)
        c.text(xline[0]-18 if first else xline[0]-8,y,name,28 if first else 25,'right')
    c.text(37 if first else 485,(y0+y1)/2,'cell type',25,'center',rotation=90)
    if not first:
        c.text(1240,1185,c.caption['F_title'],28,'center')
    cmap=D_MAP if first else F_MAP
    m=(18.5**2-12**2)/60 if first else (18**2-10**2)/40
    b=12**2-m*30 if first else 10**2-m*10
    diameter=lambda n:2*np.sqrt(b+m*np.asarray(n))
    c.dots(d.gene.map(xmap),d.cell_type.map(ymap),diameter(d.neglog10_FDR),
           cmap(np.clip((d.log2FC+2)/4,0,1)),edge='#101015',stroke=1.9)
    rotation=43 if first else 56
    fs=min(24 if first else 21, (x1-x0)/max(1,len(genes)-1)*(0.73 if first else .97))
    if not first: fs=min(fs,112/max(1,max(width(g,1,italic=True) for g in genes)))
    for gene,x in zip(genes,xx):
        c.text(x+7,y1+(31 if first else 22),gene,fs,'right','center',italic=True,
               rotation=rotation,rotation_mode='anchor')
    lx,ly=(1911,763) if first else (1950,1242)
    c.gradient(lx,ly,22,138 if first else 112,cmap,-2,2,[-2,-1,0,1,2],'Log2 FC',17)
    tx,ty=(1923,927) if first else (1961,1384)
    c.text(tx+12,ty,'−log10(FDR)',17,'center')
    steps=[30,60,90] if first else [10,20,30,40,50]
    for k,v in enumerate(steps):
        y=ty+(26 if first else 29)+k*(39 if first else 35)
        c.dots([tx],[y],diameter(v),[INK])
        c.text(tx+23,y,str(v),17)


def overlap(c):
    t=c.caption; counts=c.tables['E_counts'].set_index('region')['count']
    c.rect(105,1180,239,36,'#AECAB2','#777777',1.4,radius=18)
    c.text(224,1199,t['E_title'],29,'center')
    c.ellipse(232,1428,393,400,'none','#006720',4)
    for x,y,w,h,color in [(210,1413,193,190,'#526E50'),(285,1350,136,139,'#799BCC'),
                            (265,1502,159,158,'#FFC657'),(124,1461,116,117,'#E96B6D')]:
        c.ellipse(x,y,w,h,mc.to_rgba(color,.74),'#565252',3.2)
    for k,x,y in [('DEG only',182,1380),('score 1 only',313,1342),('score 1 & DEG',258,1372),
                  ('score 2 only',280,1520),('score 2 & DEG',236,1464),('score 3 only',98,1467),('score 3 & DEG',152,1443)]:
        c.text(x,y,f'{counts[k]:g}',27,'center',bold=True)
    c.text(208,1304,t['E_degs'],27,'center',bold=True,color='#183B1D')
    c.text(368,1420,t['E_1'],27,'center',bold=True,color='#306C9E')
    c.text(265,1593,t['E_2'],27,'center',bold=True,color='#E89900')
    c.text(139,1540,t['E_3'],27,'center',bold=True,color='#CD2039')


def enrichment(c):
    df=c.tables['G_GO']
    c.text(421,1712,c.caption['G_title'],25,'center')
    left,right,top,bot=380,584,1739,2083
    low=min(.009,float(df.gene_ratio.min())*.9); high=max(.084,float(df.gene_ratio.max())*1.07)
    x=lambda v:left+(v-low)/(high-low)*(right-left)
    for tick in MaxNLocator(nbins=4).tick_values(low,high):
        if low<=tick<=high:
            xx=x(tick);c.line(xx,top,xx,bot,'#CDCACA',1.25)
            c.line(xx,bot,xx,bot+5);c.text(xx,bot+18,f'{tick:.2f}',17,'center')
    ys=np.linspace(top+20,bot-20,len(df)) if len(df)>1 else [(top+bot)/2]
    for term,y in zip(df.term,ys):
        c.line(left,y,right,y,'#CDCACA',1.25);c.line(left-5,y,left,y)
        fs=min(21,max(9,350/max(.1,width(term,1))))
        c.text(left-8,y,term,fs,'right')
    c.rect(left,top,right-left,bot-top,stroke=1.7,z=3)
    p=-np.log10(df.p_value.to_numpy()); lo=min(2,np.floor(p.min())); hi=max(8,np.ceil(p.max()))
    diameter=lambda n:6.8*np.sqrt(np.asarray(n))
    c.dots(x(df.gene_ratio),ys,diameter(df.gene_count),GO_MAP(np.clip((p-lo)/(hi-lo),0,1)),edge=INK,stroke=1.7)
    c.text(482,2120,'Gene Ratio',22,'center')
    c.gradient(623,1779,20,99,GO_MAP,lo,hi,([2,4,6,8] if (lo,hi)==(2,8) else [v for v in MaxNLocator(nbins=4).tick_values(lo,hi) if lo<=v<=hi]),'',16)
    c.text(611,1828,'−log10(pvalue)',17,'center',rotation=90)
    counts=[2.5,5,7.5,10,12.5] if df.gene_count.max()<=15 else np.linspace(df.gene_count.max()/5,df.gene_count.max(),5)
    for i,n in enumerate(counts):
        y=1957+26*i;c.dots([637],[y],diameter(n),[INK]);c.text(649,y,f'{n:.1f}',17)
    c.text(612,2010,'Gene Counts',17,'center',rotation=90)

