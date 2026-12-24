"""Panel I · 启动子突变与报告基因活性
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 启动子序列示意、构建体和各组活性。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_I.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_promoter import (BASE, FancyArrowPatch, FancyBboxPatch, INK, LAVENDER, MINT, PT, PURPLE, Rectangle, TEAL, axes, csv, legend, np, simple_axis)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_promoter.py · L17–68
def _schematic(fig):
    # Pixel coordinates are kept explicit so the source's asymmetric layout is
    # stable when changing the overall physical export size.
    ax=axes(fig,20,1392,545,374,name='I_promoter_schematic',off=True)
    ax.set_xlim(20,565); ax.set_ylim(1766,1392)
    for y,label,mut1,mut2 in [(1457,'WT',False,False),
                             (1517,'MUT1',True,False),
                             (1580,'MUT2',False,True),
                             (1643,'MUT12',True,True)]:
        ax.add_patch(Rectangle((64,y-13),365,26,facecolor=LAVENDER,edgecolor='none'))
        ax.add_patch(Rectangle((429,y-13),67,26,facecolor=TEAL,edgecolor='none'))
        for x,mut in [(118,mut1),(384,mut2)]:
            ax.add_patch(FancyBboxPatch((x-7,y-20),14,40,
                         boxstyle='round,pad=0,rounding_size=7',
                         facecolor=PURPLE,edgecolor='none'))
            if mut:
                ax.plot([x-20,x+20],[y-20,y+20],color='red',lw=.9)
                ax.plot([x-20,x+20],[y+20,y-20],color='red',lw=.9)
        ax.text(463,y,'Luc',fontsize=24*PT,ha='center',va='center')
        ax.text(498,y,label,fontsize=23*PT,ha='left',va='center')
    for x,label in [(59,'ZRE1: -1928'),(319,'ZRE2: -419')]:
        ax.text(x,1404,label,fontsize=23*PT,ha='left',va='center')
    for x in [92,356]:
        ax.plot([x,x+31],[1430,1430],color=INK,lw=.8)
        ax.plot([x+31,x+23],[1430,1422],color=INK,lw=.8)
    ax.plot([144,113],[1483,1483],color=INK,lw=.8)
    ax.plot([113,121],[1483,1491],color=INK,lw=.8)
    ax.plot([410,379],[1483,1483],color=INK,lw=.8)
    ax.plot([379,387],[1483,1491],color=INK,lw=.8)
    ax.plot([421,421,475],[1444,1417,1417],color='red',lw=.85)
    ax.add_patch(FancyArrowPatch((473,1417),(491,1417),arrowstyle='-|>',
                                mutation_scale=14*PT,color='red',lw=.8))

    # Live vector text preserves the sequence design while keeping source motif
    # highlights individually editable in SVG/PDF.
    box=FancyBboxPatch((20,1675),535,91,boxstyle='round,pad=0,rounding_size=27',
                      facecolor=LAVENDER,edgecolor=PURPLE,lw=.8,
                      linestyle=(0,(5,4)))
    ax.add_patch(box)
    for y,mut in [(1697,False),(1752,True)]:
        prefix='MUT' if mut else 'WT'
        ax.text(153,y,prefix+' ZRE1:',fontsize=20*PT,ha='right',va='center')
        ax.text(382,y,'ZRE2:',fontsize=20*PT,ha='right',va='center')
        for x0,sequence in [(165,'CC'+('GGAATT' if mut else 'CCCCAA')+'GT'),
                            (394,'AG'+('GAATTC' if mut else 'TTGGGG')+'AC')]:
            for j,base in enumerate(sequence):
                color=('red' if mut else TEAL) if 2<=j<=7 else INK
                ax.text(x0+13*j,y,base,color=color,fontsize=21*PT,ha='center',va='center')
    # Shared base-column geometry keeps both rows and each match line aligned.
    for x0 in [165,394]:
        for j in range(2,8):
            ax.plot([x0+13*j]*2,[1715,1732],color=INK,lw=.65)

# panel_promoter.py · L82–127
def _reporter(fig):
    ax=axes(fig,590,1414,365,265,name='I_reporter_activity')
    simple_axis(ax)
    means={'Vector':[1.0,2.49,1.84,4.10],
           'OE-ZBTB10':[.32,1.76,1.35,3.82]}
    centers=np.array([3.8,2.8,1.8,.8])
    offsets=[.20,-.20]
    labels=['WT','MUT1','MUT2','MUT12']
    records=[]
    for group,col,fill,off in [('Vector',PURPLE,LAVENDER,.20),
                              ('OE-ZBTB10',TEAL,MINT,-.20)]:
        for i,(y,mean) in enumerate(zip(centers,means[group])):
            reps=np.array([mean-.04,mean+.025,mean+.005])
            y0=y+off
            ax.barh(y0,reps.mean(),height=.36,color=fill,edgecolor=INK,lw=.6)
            sem=reps.std(ddof=1)/np.sqrt(len(reps))
            ax.errorbar(reps.mean(),y0,xerr=sem,color=INK,lw=.6,capsize=1.8,zorder=4)
            ax.scatter(reps,y0+np.array([-.105,0,.105]),s=(9.5*PT)**2,
                       facecolor=col,edgecolor=INK,linewidth=.55,zorder=5)
            for rep,value in enumerate(reps,1):
                records.append({'data_status':'synthetic demonstration',
                     'construct':labels[i],'group':group,'replicate':rep,
                     'relative_luciferase_activity':float(value)})
    # Comparison strings reproduce the source's display syntax only.
    for i,y in enumerate(centers):
        p_x=[.48,2.03,1.43,4.27][i]
        t_x=[None,2.73,2.10,None][i]
        if i==0:
            ax.text(.48,y-.20,'<0.0001',color=PURPLE,fontsize=21*PT,va='center')
        else:
            ax.text(p_x,y-.20,'<0.0001',color=PURPLE if i<3 else TEAL,
                    fontsize=21*PT,va='center',clip_on=False)
            ax.text(t_x if t_x is not None else 4.11,y+.20,'<0.0001',
                    color=TEAL,fontsize=21*PT,va='center',clip_on=False)
    ax.set_xlim(0,5); ax.set_ylim(.25,4.4)
    ax.set_xticks(np.arange(6)); ax.set_yticks(centers)
    ax.set_yticklabels([])
    ax.tick_params(axis='y',length=5,pad=2)
    ax.set_xlabel('Relative luciferase activity',fontsize=23*PT,labelpad=2)
    legend(fig,761,1427,[('Vector',PURPLE),('OE-ZBTB10',TEAL)],
           size=22,dy=26,marker_px=16)
    out=BASE/'data'/'promoter_demo.csv'
    out.parent.mkdir(exist_ok=True)
    with out.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=records[0].keys())
        writer.writeheader();writer.writerows(records)

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    _schematic(fig)
    _reporter(fig)
    (letter, x, y) = ('I', 12, 1371)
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
        fig.savefig(out / f"panel_I.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
