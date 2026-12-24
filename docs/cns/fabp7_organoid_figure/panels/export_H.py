"""Panel H · 对照与 ASD 类脑器官
示例来自既有工作簿，图标与显微图取自参考图。替换图片时请核对比例尺。 仅供版式参考。
修改位置见 Captions 与 Images 中的 H 组图位。Figure_data.xlsx、images/。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_H.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (Canvas, ROOT, read_inputs)


# panels_validation.py · L10–21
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

def build_panel():
    c = Canvas(ROOT, read_inputs(ROOT))
    fig = c.fig
    workflow(c)
    (label, x, y) = ('H', 689, 1707)
    c.text(x, y, label, 59)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    fw, fh = fig.get_size_inches()
    box = (Bbox.from_extents(664/2068*fw, (1-2160/2698)*fh, 1095/2068*fw, (1-1660/2698)*fh)).padded(.042)
    for ext in formats:
        fig.savefig(out / f"panel_H.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
