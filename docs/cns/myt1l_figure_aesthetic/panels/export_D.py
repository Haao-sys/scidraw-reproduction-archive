"""Panel D · 各基因型的细胞核数
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 三个基因型的重复样本数值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_D.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_qc import (BASE, BLUE, GROUPS, PT, axes, np, pd, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_qc.py · L46–56
def draw_panel_d(fig):
    text(fig,654,370,'31 clusters',23,ha='center');text(fig,638,394,'216,830 nuclei',22,ha='center')
    ax=axes(fig,(629,409,72,75),'D')
    vals=np.rint(np.array([[24500,22500,29300],[22900,23800,25900],[18300,29200,28930]]) * 216830/225330).astype(int)
    vals[-1,-1]+=216830-vals.sum()
    pd.DataFrame([(g,r+1,int(v)) for g,row in zip(GROUPS,vals) for r,v in enumerate(row)],columns=['genotype','replicate','synthetic_nuclei']).to_csv(BASE/'source_data/qc_demo_cluster_counts.csv',index=False)
    for i,row in enumerate(vals):
        left=0
        for v in row:ax.barh(2-i,v,left=left,height=.66,color=BLUE[i],edgecolor='#777777',linewidth=.45);left+=v
        text(fig,704,420+i*25,'n=3',16)
    ax.set_ylim(-.6,2.5);ax.set_xlim(0,90000);ax.set_yticks([2,1,0],GROUPS);ax.set_xticks([0,75000],['0','75k']);ax.tick_params(labelsize=16*PT,length=2)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_d(fig)
    (letter, x, y) = ('D', 530, 338)
    panel(fig, letter, x, y)
    return fig

def export(dpi=720, formats=("png", "pdf")):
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
