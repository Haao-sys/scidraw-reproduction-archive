"""Panel l · 差异表达与基因标注
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 展示点、分组颜色与标注位置。source_data/volcano_display_pixels.csv。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_l.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_bottom import (BASE, H, Line2D, PT, VOLCANO_COLORS, W, axes, extract_volcano, np, pd, simple_axis, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_bottom.py · L106–144
def draw_volcano(fig):
    ax=axes(fig,128,1454,487,291,name='l_volcano')
    ax.set(xlim=(-5.36,5.43),ylim=(-.55,30.1),xticks=[-5,-2.5,0,2.5,5],yticks=[0,10,20,30])
    simple_axis(ax)
    ax.set_xlabel('log(fold change)',labelpad=2)
    ax.set_ylabel(r'$-\log_{10}$($P$-value)',labelpad=3)
    df=extract_volcano()
    for group,color in VOLCANO_COLORS.items():
        d=df[df.group==group]
        ax.scatter(d.log_fold_change_display_estimate,d.neg_log10_p_display_estimate,
               c=d[['r','g','b']].to_numpy(),s=(1.25*PT)**2,edgecolors='none',alpha=1,rasterized=True)
    # Top-censored black marks are transcribed as visual locations only.
    top_x=np.r_[np.linspace(-.75,-.32,7),np.linspace(.16,1.01,15),[1.12,1.47,1.61,1.97,2.26]]
    ax.scatter(top_x,np.full(len(top_x),29.78),s=(4.8*PT)**2,c='black',linewidths=0)
    ax.scatter([4.92,4.92],[0,.25],s=3.5,c='black',linewidths=0)
    ax.axhline(1.3,color='#555555',lw=.65,ls=(0,(3,3)))
    ax.axvline(-.58,color='#888888',lw=.55,ls=(0,(6,6)))
    ax.axvline(.42,color='#888888',lw=.55,ls=(0,(6,6)))
    ann=[('Smarca5',.45,29.7,1.90,29.10),('Smc4',.27,24.3,-.65,26.4),
      ('Polk',.66,21.2,1.10,26.3),('Smarce1',.33,20.4,-1.07,22.1),
      ('Ccnd1',.34,18.5,2.20,23.3),('Ercc5',.51,16.8,1.28,19.0),
      ('Fxr1',.41,18.6,-.75,17.3),('Atf4',-1.65,15.0,-2.47,13.2),
      ('Setd2',.25,15.2,-1.30,13.0),('Epc2',.35,14.9,2.18,14.95),
      ('Pold3',.29,12.0,1.18,13.0),('Polq',.31,11.3,-.58,9.15),
      ('Rad21',.17,7.10,1.19,7.86),('Cirbp',-.69,7.80,-1.67,5.62),
      ('Ebf1',-1.12,2.68,-2.93,4.97),('Uba52',-.57,1.44,-.10,3.27),
      ('Bcl6',-.73,.70,-2.08,.55)]
    for name,x,y,lx,ly in ann:
        ax.scatter(x,y,marker=(8,2,0),s=17,c='#B94343',linewidths=.65,zorder=5)
        ax.annotate(name,xy=(x,y),xytext=(lx,ly),fontsize=10.8*PT,fontstyle='italic',
            color='#AD43DD',ha='left',va='center',zorder=6,
            bbox=dict(fc='white',ec='none',pad=.25),
            arrowprops=dict(arrowstyle='-',color='#C784E8',lw=.8,shrinkA=1,shrinkB=2))
    for x,name in zip([204,258,310],['Down','None','Up']):
        fig.add_artist(Line2D([x/W],[1-1439/H],marker='o',linestyle='none',
            markerfacecolor=VOLCANO_COLORS[name],markeredgewidth=0,markersize=2.0,transform=fig.transFigure))
        text(fig,x+7,1439,name,size=13)
    pd.DataFrame(ann,columns=['gene','x_display_value','y_display_value','label_x','label_y']).to_csv(
            BASE/'source_data/volcano_annotations_display_estimates.csv',index=False)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_volcano(fig)
    (letter, x, y) = ('l', 40, 1430)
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
        fig.savefig(out / f"panel_l.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
