"""Panel j · 激活与抑制通路的 GO 富集
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 GO_TERMS、基因比例、基因数与校正 P 值。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_j.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_bottom import (BASE, GO_TERMS, H, Line2D, LinearSegmentedColormap, Normalize, PT, Rectangle, W, axes, mpl, np, pd, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_bottom.py · L28–75
def draw_go(fig):
    cmap=LinearSegmentedColormap.from_list('go_reference',['#D76B6B','#AC8196','#458EB7'])
    norm=Normalize(.0003,.0022)
    activated={4:(.75,5,.00042),6:(.715,12,.0013),12:(.43,4,.0011),
      13:(.401,2,.0016),14:(.401,2,.00165),15:(.274,5,.0010),16:(.233,8,.00092),
      17:(.225,8,.0011),18:(.210,8,.0021),19:(.16,6,.00135)}
    suppressed={0:(.835,8,.00045),1:(.802,6,.00055),2:(.802,6,.00075),
      3:(.802,6,.00135),5:(.751,5,.00072),7:(.701,10,.0006),8:(.667,2,.0016),
      9:(.607,20,.00130),10:(.589,20,.0014),11:(.589,20,.0014)}
    records=[]
    for name,x,d in [('Activated',290,activated),('Suppressed',512,suppressed)]:
        ax=axes(fig,x,1018,218,365,name='j_'+name)
        ax.set(xlim=(.13,.87),ylim=(19.6,-.6),xticks=[.2,.4,.6,.8],yticks=range(20))
        ax.set_xticks(np.arange(.2,.81,.1),minor=True)
        ax.set_yticklabels([])
        ax.tick_params(axis='y',length=0)
        ax.tick_params(axis='x',labelsize=13*PT,length=2)
        ax.tick_params(axis='x',which='minor',length=0)
        ax.set_axisbelow(True)
        ax.grid(True,axis='both',which='major',color='#EAEAEA',lw=.65)
        ax.grid(True,axis='x',which='minor',color='#EAEAEA',lw=.65)
        for s in ax.spines.values():s.set(linewidth=.5,color='#666666')
        for row,(ratio,count,pval) in d.items():
            ax.scatter(ratio,row,s=count*.88,c=[cmap(norm(pval))],edgecolor='#171717',linewidth=.67,zorder=3)
            records.append(dict(panel='j',direction=name,term=GO_TERMS[row].replace('\n',' '),
                ratio_display_estimate=ratio,count_display_estimate=count,adjusted_p_display_estimate=pval))
        fig.add_artist(Rectangle((x/W,1-1018/H),218/W,13/H,transform=fig.transFigure,
                fc='#D6D6D6',ec='#666666',lw=.5))
        text(fig,x+109,1011.5,name,ha='center',size=13)
    for i,term in enumerate(GO_TERMS):
        y=1018+(i+.6)/20.2*365
        multiline='\n' in term
        t=text(fig,284,y,term,ha='right',size=10.10 if multiline else 10.65,linespacing=.81)
        if i in [4,12,13,14,15,16,17,18,19]:
            t.set_bbox(dict(boxstyle='square,pad=0.06',fc='none',ec='#ED1735',lw=.65))
    text(fig,510,1418,'Gene ratio',size=13,ha='center')
    text(fig,741,1108,'Adjusted\n$P$ value',size=13,va='top',linespacing=1.0)
    cax=axes(fig,743,1133,14,62,name='j_colorbar')
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_ticks([.0005,.0010,.0015,.0020]); cb.ax.invert_yaxis()
    cb.ax.set_yticklabels(['0.0005','0.0010','0.0015','0.0020'])
    cb.ax.tick_params(labelsize=12.5*PT,pad=1,length=1.8,width=.4,color='white');cb.outline.set_linewidth(.4)
    text(fig,743,1214,'Count',size=13)
    for y,count in zip([1231,1244,1258,1274],[5,10,15,20]):
        fig.add_artist(Line2D([752/W],[1-y/H],marker='o',linestyle='none',markerfacecolor='white',
                  markeredgecolor='#222222',markeredgewidth=.65,markersize=np.sqrt(count*.88),transform=fig.transFigure))
        text(fig,763,y,str(count),size=12.5)
    pd.DataFrame(records).to_csv(BASE/'source_data/go_display_estimates.csv',index=False)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_go(fig)
    (letter, x, y) = ('j', 5, 972)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_j.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
