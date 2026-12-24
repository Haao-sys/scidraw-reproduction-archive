"""Panel G · 下调基因的 GO 富集
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 G_GO 中的 term、gene_ratio、gene_count、p_value。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_G.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_expression import (GO_MAP, INK, MaxNLocator, np, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L196–221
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    enrichment(c)
    (label, x, y) = ('G', 7, 1702)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(-10/2068*fw, (1-2160/2698)*fh, 701/2068*fw, (1-1657/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_G.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
