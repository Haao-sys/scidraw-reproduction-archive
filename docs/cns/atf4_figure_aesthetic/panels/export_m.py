"""Panel m · 两组基因表达与检出比例
显示点与轮廓来自参考图估读，网络连线为示意。 仅供版式参考。
修改位置见 基因名称、表达均值与阳性比例。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_m.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_bottom import (BASE, CONTROL, H, Line2D, MUTANT, Normalize, PT, W, axes, mpl, np, pd, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_bottom.py · L146–175
def draw_dots(fig):
    genes=['Bcl6','Ebf1','Atf4','Apc2','Cars','Uba52','Cirbp','Ate1','Rtn1','Ppp2r2b',
           'Rpl37','Rps27','Epha5','Nedd4l','Wdr76','Ckb','Bach2']
    fractions=np.array([[7,10,21,17,20,19,34,38,37,46,64,65,68,85,79,79,86],
                        [5,5,8,13,15,17,25,29,33,39,64,57,56,85,78,79,85]])
    means=np.array([[.10,.10,.23,.15,.18,.20,.32,.35,.39,.64,.79,.75,1.17,1.52,1.05,1.08,1.72],
                    [.08,.06,.08,.10,.11,.14,.21,.26,.29,.44,.60,.52,.81,1.30,.94,.90,1.48]])
    ax=axes(fig,750,1625,464,58,name='m_dotplot')
    norm=Normalize(0,1.7);cmap=mpl.colormaps['Reds']
    for row in range(2):
        ax.scatter(np.arange(len(genes)),np.full(len(genes),row),s=(fractions[row]/80*7.0)**2,
                   c=means[row],cmap=cmap,norm=norm,edgecolors='#444444',linewidth=.48)
    ax.set(xlim=(-.8,16.8),ylim=(1.9,-.9),xticks=range(17),yticks=[0,1],yticklabels=[CONTROL,MUTANT])
    ax.set_xticklabels(genes,rotation=90,fontstyle='italic')
    ax.tick_params(axis='both',length=0,pad=3,labelsize=13.8*PT,labelcolor='#222222')
    for spine in ax.spines.values():spine.set(linewidth=.5,color='#444444')
    text(fig,1294,1546,'Fraction of cells\nin group (%)',size=13,ha='center',linespacing=1.05)
    for x,fraction in zip([1248,1276,1304,1333],[20,40,60,80]):
        fig.add_artist(Line2D([x/W],[1-1583/H],marker='o',linestyle='none',markerfacecolor='#909090',
                  markeredgecolor='#444444',markeredgewidth=.5,markersize=fraction/80*7.0,transform=fig.transFigure))
        text(fig,x,1610,str(fraction),size=13,ha='center')
        fig.add_artist(Line2D([x/W,x/W],[1-1595/H,1-1601/H],lw=.5,color='#555555',transform=fig.transFigure))
    text(fig,1294,1646,'Mean expression\nin group',size=13,ha='center',linespacing=1.05)
    cax=axes(fig,1240,1669,111,15,name='m_colorbar')
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal')
    cb.set_ticks([.5,1.0,1.5]);cb.ax.tick_params(labelsize=12*PT,pad=1,length=2,width=.4)
    cb.outline.set_linewidth(.4)
    data=[dict(gene=g,group=['control','conditional deletion'][row],fraction_display_estimate=fractions[row,i],
       mean_expression_display_estimate=means[row,i]) for row in range(2) for i,g in enumerate(genes)]
    pd.DataFrame(data).to_csv(BASE/'source_data/dotplot_display_estimates.csv',index=False)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_dots(fig)
    (letter, x, y) = ('m', 632, 1492)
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
        fig.savefig(out / f"panel_m.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
