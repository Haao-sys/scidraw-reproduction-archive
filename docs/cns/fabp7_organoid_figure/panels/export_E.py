"""Panel E · SFARI 基因与差异基因交集
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 E_counts 中七个互斥区域的计数。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_E.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels_expression import (mc)
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L179–193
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    overlap(c)
    (label, x, y) = ('E', 6, 1174)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(-9/2068*fw, (1-1660/2698)*fh, 458/2068*fw, (1-1130/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_E.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
