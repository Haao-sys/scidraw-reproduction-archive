"""Panel H · 预测指数与治疗指数
数值为模拟示例，图中 p、q 标注只展示排版。 仅供版式参考。
修改位置见 h_index_data() 中治疗、细胞类型和指数。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_H.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from figure_layout import (BANDS, CELL_COLORS, FancyArrowPatch, H, LOGICAL_DPI, SIZE, TREATMENTS, W, apply_style, axes, band, dot, h_index_data, label, np, panel, pd, style_axis, superscript)


# figure_layout.py · L171–219
def draw_h(fig, payload):
    xs = [524, 628, 733, 838]
    yranges = [[(-.25,.14),(-.34,.18),(-.30,.34),(-.48,.65)],
               [(-.49,.28),(-.16,.22),(-.45,.67),(-.85,.15)]]
    yticks = [[[-.2,-.1,0,.1],[-.3,-.2,-.1,0,.1],[-.2,-.1,0,.1,.2,.3],[-.4,-.2,0,.2,.4,.6]],
              [[-.4,-.2,0,.2],[-.1,0,.1,.2],[-.4,-.2,0,.2,.4,.6],[-.8,-.6,-.4,-.2,0]]]
    for c,x in enumerate(xs):
        band(fig, x, 10, 77, 12, TREATMENTS[c], BANDS[c])
        for r,top in enumerate([32,130]):
            ax=axes(fig,x,top,77,85 if not r else 84,name=f'H_{r}_{c}')
            values = payload[r][c]
            if isinstance(values, pd.DataFrame):
                names=values['cell_type'].tolist(); yy=values['value'].to_numpy()
            else:
                names=list(CELL_COLORS); yy=np.asarray(values)
            order=np.argsort(yy,kind='stable'); yy=np.asarray(yy)[order]
            names=[names[i] for i in order]
            xx=np.linspace(.45,len(yy)-.45,len(yy))
            ax.vlines(xx,0,yy,colors='#D8D5D6',lw=2.3,alpha=.18,zorder=1)
            for i,(name,value) in enumerate(zip(names,yy)):
                size=5.5 + 14.5*min(abs(value)/.45,1)
                ax.scatter(xx[i],value,s=size,c=CELL_COLORS.get(name,'#888888'),
                           edgecolors='none',linewidths=0,alpha=.88,zorder=3)
            ax.axhline(0,color='#252525',lw=.62)
            ax.axhline(0,color='white',lw=.4,ls=(0,(2,2)))
            ax.set(xlim=(0,len(yy)),ylim=yranges[r][c],xticks=[],yticks=yticks[r][c])
            ax.set_yticklabels([f'{t:.1f}' for t in yticks[r][c]])
            style_axis(ax,full=True)
            ax.tick_params(axis='y',length=1.5,pad=1)
    # Two vertical labels with a red-to-green directional arrow rail.
    for text,y in [('Predictive Index',74),('Therapeutic Index',173)]:
        label(fig,481,y,text,size=10.1,rotation=90,ha='center')
    for top,bottom in [(34,117),(131,214)]:
        center=(top+bottom)/2
        fig.add_artist(FancyArrowPatch((500/W,1-center/H),(500/W,1-(top+2)/H),
                       transform=fig.transFigure,arrowstyle='-|>',mutation_scale=5,
                       linewidth=.45,color='#C66D77'))
        fig.add_artist(FancyArrowPatch((500/W,1-center/H),(500/W,1-(bottom-2)/H),
                       transform=fig.transFigure,arrowstyle='-|>',mutation_scale=5,
                       linewidth=.45,color='#6C9D89'))
        label(fig,493,top+19,'Fav.',size=9.0,rotation=90,ha='center')
        label(fig,493,bottom-20,'Unfav.',size=9.0,rotation=90,ha='center')
    # Five paired columns exactly as in the source (top/bottom within each column).
    legend=[('Myeloid','CD56+ NK'),('pDC','Mast'),('CD4+ T','CD16+ NK'),
            ('Plasma','CD20+ B'),('Bfoc','CD8+ T')]
    for x,pair in zip([533,624,686,760,840],legend):
        for y,name in zip([229,242],pair):
            dot(fig,x,y,CELL_COLORS[name],3.5)
            label(fig,x+6,y,superscript(name),size=9.3)

def build_panel():
    apply_style()
    fig=plt.figure(figsize=SIZE,dpi=LOGICAL_DPI,facecolor='white')
    panel(fig, 'H', 451, 17)
    hdf=h_index_data()
    hdf['cell_type']=hdf.cell_type.map(lambda n:n.replace(' NK','+ NK').replace(' T','+ T').replace(' B','+ B') if n.startswith('CD') else n)
    h=[[hdf.loc[(hdf.row==r)&(hdf.treatment==TREATMENTS[c]),['cell_type','value']].copy() for c in range(4)] for r in range(2)]
    draw_h(fig, h)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_H.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
