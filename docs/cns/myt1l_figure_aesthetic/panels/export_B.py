"""Panel B · 细胞核数、基因数和 UMI
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 各基因型的核计数与箱线统计。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_B.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_qc import (BASE, BLUE, GROUPS, PT, _save, axes, np, pd, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_qc.py · L16–44
def draw_panel_b(fig):
    data=_save();rng=np.random.default_rng(1414)
    ax=axes(fig,(997,60,142,220),'B_Nuclei')
    for i,g in enumerate(GROUPS):
        vals=np.array(data['nuclei'][g]);ax.bar(i,vals.mean(),width=.9,color=BLUE[i],edgecolor='#777777',linewidth=.45)
        ax.errorbar(i,vals.mean(),yerr=vals.std(ddof=1),color='#333333',lw=.65,capsize=2,capthick=.6)
        ax.scatter(i+np.array([-.14,.02,.15]),vals,c='black',s=7*PT,zorder=4)
    ax.set_ylim(-1500,32000);ax.set_yticks([0,10000,20000,30000],['0','10,000','20,000','30,000']);ax.set_xlim(-.6,2.6)
    ax.set_xticks(range(3),GROUPS,rotation=45,ha='right');ax.tick_params(labelsize=22*PT)
    text(fig,1068,30,'Nuclei',28,ha='center')
    records=[]
    for title,box,lim,ticks in [('Genes',(1230,60,144,220),5200,[0,1000,2000,3000,4000,5000]),('UMIs',(1467,60,143,220),10500,[0,2500,5000,7500,10000])]:
        ax=axes(fig,box,'B_'+title)
        stats=[];positions=[]
        for g in range(3):
            for r in range(3):
                if title=='Genes':
                    med=[1450,1850,1800,1650,1950,2080,1900,1750,1660][g*3+r]
                    q1=med-360;q3=med+420;lo=500+50*r;hi=[3200,3650,3750,3510,4300,3900,3800,3700,3600][g*3+r]
                else:
                    med=[2400,3400,3250,2700,3990,3350,3300,3200,2950][g*3+r]
                    q1=med-780;q3=med+1400;lo=700+100*r;hi=[8200,8250,7000,7200,9800,8600,8000,7600,7550][g*3+r]
                d=dict(med=med,q1=q1,q3=q3,whislo=lo,whishi=hi,fliers=[]);stats.append(d);positions.append(g+(r-1)*.22)
                records.append(dict(metric=title,genotype=GROUPS[g],replicate=r+1,**{k:v for k,v in d.items() if k!='fliers'}))
        bp=ax.bxp(stats,positions=positions,widths=.21,showfliers=False,showcaps=False,patch_artist=True,manage_ticks=False,boxprops={'linewidth':.45,'edgecolor':'#777777'},medianprops={'color':'#555555','linewidth':.7},whiskerprops={'color':'#888888','linewidth':.45})
        for i,p in enumerate(bp['boxes']):p.set_facecolor(BLUE[i//3])
        ax.set_ylim(-lim*.025,lim);ax.set_xlim(-.6,2.6);ax.set_yticks(ticks,[f'{v:,}' if title=='UMIs' else str(v) for v in ticks]);ax.set_xticks(range(3),GROUPS,rotation=45,ha='right');ax.tick_params(labelsize=22*PT)
        text(fig,box[0]+box[2]/2,30,title,28,ha='center')
    pd.DataFrame(records).to_csv(BASE/'source_data/qc_demo_box_summary.csv',index=False)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_b(fig)
    (letter, x, y) = ('B', 901, 0)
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
        fig.savefig(out / f"panel_B.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
