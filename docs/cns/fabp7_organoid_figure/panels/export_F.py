"""Panel F · 差异基因与评分基因交叠
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 F_overlap 中的 log2FC 和 neglog10_FDR。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_F.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_expression import (D_MAP, F_MAP, INK, np, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L140–176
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    matrix(c, 'F')
    (label, x, y) = ('F', 433, 1175)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(413/2068*fw, (1-1677/2698)*fh, 2066/2068*fw, (1-1130/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_F.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
