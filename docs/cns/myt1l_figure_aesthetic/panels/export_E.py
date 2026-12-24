"""Panel E · 基因型混合度 iLISI
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 混合度得分与频率。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_E.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_qc import (BASE, PT, axes, np, pd, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_qc.py · L58–64
def draw_panel_e(fig):
    text(fig,654,559,'iLISI (geno)',20,ha='center');ax=axes(fig,(585,573,127,29),'E')
    x=np.linspace(1,3,220);y=(.05+1.7/(1+np.exp(-4.5*(x-2.56))))*np.minimum(1,(3.025-x)/.035)
    ax.fill_between(x,y,color='#AAAAAA');ax.plot(x,y,color='#222222',lw=.65);ax.axvline(2.75,color='#333333',ls=(0,(2,2)),lw=.5)
    ax.set_xlim(.9,3.07);ax.set_ylim(0,1.65);ax.set_xticks([1,2,3]);ax.set_yticks([]);ax.tick_params(labelsize=18*PT,length=2)
    text(fig,567,587,'Freq',19,rotation=90,ha='center');text(fig,648,640,'score',20,ha='center')
    pd.DataFrame({'score':x,'synthetic_density':y}).to_csv(BASE/'source_data/qc_demo_ilisi.csv',index=False)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_e(fig)
    (letter, x, y) = ('E', 530, 518)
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
        fig.savefig(out / f"panel_E.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
