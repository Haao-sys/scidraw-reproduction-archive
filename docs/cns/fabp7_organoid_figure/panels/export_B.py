"""Panel B · 类脑器官细胞分群
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 B_UMAP 与 Cell_types。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_B.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_expression import (INK, np, width)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L39–75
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    embedding(c)
    (label, x, y) = ('B', 465, 25)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(448/2068*fw, (1-695/2698)*fh, 1215/2068*fw, (1--10/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_B.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
