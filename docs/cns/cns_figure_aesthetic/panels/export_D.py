"""Panel D · 治疗前后免疫细胞比例
数值为模拟示例，图中 p、q 标注只展示排版。 仅供版式参考。
修改位置见 d_box_data() 中四类细胞的样本比例。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_D.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from figure_layout import (D_BOTTOM, D_TOP, LINEAGE, LOGICAL_DPI, SIZE, apply_style, axes, band, bracket, d_box_data, label, np, panel, scatter_box)


# figure_layout.py · L143–168
def draw_d(fig, payload):
    xs = [54, 153, 252, 349]
    titles = ['T cells', 'B cells', 'NK cells', 'Myeloid cells']
    colors = [LINEAGE['T cells'], LINEAGE['B cells'], LINEAGE['NK cells'], LINEAGE['Myeloid']]
    limits = [[(35, 105), (0, 42), (0, 22), (0, 72)], [(30, 90), (0, 85), (0, 14), (0, 90)]]
    ticks = [[[40,60,80,100], [0,20,40], [0,10,20], [0,20,40,60]],
             [[30,50,70,90], [0,20,40,60,80], [0,5,10], [0,25,50,75]]]
    anno = {(0,0):[(0,1,84,'0.17;0.23'),(2,3,84,'0.16;0.23'),(1,3,98,'0.066;0.23')],
            (0,1):[(0,1,34,'0.12;0.48')], (0,3):[(1,3,62,'0.066;0.26')],
            (1,1):[(0,2,64,'0.14;0.3'),(1,3,79,'0.15;0.3')],
            (1,3):[(0,2,81,'0.15;0.36'),(2,3,63,'0.18;0.36')]}
    for c in range(4):
        band(fig, xs[c], 10, 83, 12, titles[c], colors[c])
        for r, top in enumerate([42, 141]):
            ax = axes(fig, xs[c], top, 83, 74, name=f'D_{r}_{c}')
            scatter_box(ax, payload[r][c], D_TOP if r == 0 else D_BOTTOM, 100+r*4+c)
            ax.set_ylim(limits[r][c]); ax.set_yticks(ticks[r][c])
            ax.set_xticks(np.arange(4))
            ax.set_xticklabels(['NR.Pre', 'NR.Post', 'R.Pre', 'R.Post'] if r else ['']*4,
                               rotation=45 if r else 0, ha='right' if r else 'center')
            ax.tick_params(axis='x', length=1.5 if r else 0, pad=1.7)
            for a,b,y,text in anno.get((r,c), []):
                bracket(ax,a,b,y,text,fontsize=4.25)
    label(fig, 29, 128, 'Percentage (%)', size=10.6, rotation=90)
    label(fig, 442, 80, 'Nab-PTX', size=10.3, rotation=270, ha='center')
    label(fig, 442, 179, 'Nab-PTX + ATZ', size=10.3, rotation=270, ha='center')

def build_panel():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig, 'D', 22, 17)
    dspec=d_box_data()
    d=[[dspec[r*4+c]['values'] for c in range(4)] for r in range(2)]
    draw_d(fig, d)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_D.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
