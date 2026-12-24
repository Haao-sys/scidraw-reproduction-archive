"""Panel A · 类脑器官与单细胞测序
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 A_clusters、Captions、Images。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_A.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_expression.py · L17–36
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    schematic_a(c)
    (label, x, y) = ('A', 1, 28)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(-12/2068*fw, (1-697/2698)*fh, 463/2068*fw, (1--10/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_A.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
