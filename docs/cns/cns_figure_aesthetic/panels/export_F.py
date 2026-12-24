"""Panel F · 免疫细胞分群
数值为模拟示例，图中 p、q 标注只展示排版。 仅供版式参考。
修改位置见 f_embedding_data() 的二维坐标和细胞名称。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_F.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from figure_layout import (CLUSTER_COLORS, LOGICAL_DPI, SIZE, apply_style, axes, dot, f_embedding_data, label, panel, pd, superscript)


# figure_layout.py · L316–338
def draw_f(fig, payload):
    label(fig,57,533,'Immune cell clusters',size=10.4)
    ax=axes(fig,42,547,144,129,name='F_embedding',off=True)
    if isinstance(payload,pd.DataFrame):
        df=payload
    else:
        df=pd.DataFrame(payload)
    for name,color in CLUSTER_COLORS.items():
        part=df[df.cluster==name]
        if len(part):
            ax.scatter(part.x,part.y,s=.38,alpha=.40,c=color,linewidths=0,
                       edgecolors='none',rasterized=False)
    # Coordinates are constructed to the target footprint; no fitting / deformation.
    # These are simulated normalized layout coordinates; the target footprint
    # is rectangular, unlike the equal-aspect axes for a measured embedding.
    ax.set(xlim=(.04,.92),ylim=(.10,1.05),aspect='auto')
    label(fig,35,686,'Cell cluster',size=10.3)
    left=['CD4+ T cell','CD8+ T cell','CD56+ NK cell','CD16+ NK cell','pDC']
    right=['CD20+ B cell','Follicular B cell','Plasma cell','Myeloid cell','Mast cell']
    for x,names in [(36,left),(118,right)]:
        for y,name in zip([698,708,718,728,738],names):
            dot(fig,x,y,CLUSTER_COLORS[name],3.4)
            label(fig,x+5,y,superscript(name),size=9.1)

def build_panel():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig, 'F', 22, 533)
    f=f_embedding_data().copy()
    f['cluster']=f.cell_type.map(lambda name: name.replace(' T cell','+ T cell').replace(' NK cell','+ NK cell').replace(' B cell','+ B cell') if name.startswith('CD') else name)
    draw_f(fig, f)
    return fig

def export(dpi=720, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_F.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
