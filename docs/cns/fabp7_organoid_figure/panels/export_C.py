"""Panel C · 敲低组差异基因分布
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 C_DEG 中的 cell_type、gene、log2FC、label。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_C.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_expression import (MaxNLocator, np, separated, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L89–137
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    deg_strip(c)
    (label, x, y) = ('C', 1208, 25)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(1190/2068*fw, (1-707/2698)*fh, 2070/2068*fw, (1--10/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_C.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
