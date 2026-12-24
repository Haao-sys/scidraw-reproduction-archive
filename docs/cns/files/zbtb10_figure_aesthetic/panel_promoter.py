"""Editable promoter/reporter panel and preserved reference blot crops.

The reporter arrays are demonstration values. Displayed comparison labels follow
the supplied figure; they are not newly calculated statistical results. Blot
pixels are rectangular, unenhanced crops of the supplied figure.
"""
from pathlib import Path
import csv
import json
import numpy as np
from PIL import Image
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch
from layout import (BASE,W,H,PT,TEAL,PURPLE,LAVENDER,MINT,INK,
                    axes,text,legend,simple_axis)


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


def _inline_text(ax,x,y,parts,size):
    """Lay out color runs using actual Arial advances in source-pixel units."""
    fig=ax.figure
    renderer=fig.canvas.get_renderer()
    for word,color in parts:
        obj=ax.text(x,y,word,color=color,fontsize=size*PT,ha='left',va='center')
        ext=obj.get_window_extent(renderer)
        # Source logical units and display units differ by the figure DPI.
        x += ext.width/(ax.get_window_extent(renderer).width/545)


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


def _blot(fig):
    raw=BASE/'assets'/'reference.png'
    im=Image.open(raw)
    # Displayed image coordinates are scaled separately in x/y; this is a crop,
    # not an enhancement, synthesis, denoising or selective band manipulation.
    source_rows=[('ACSL4',79,(1090,1482,1323,1534)),
                 ('SLC7A11',55,(1090,1544,1323,1594)),
                 ('GPX4',20,(1090,1607,1323,1656)),
                 ('GAPDH',36,(1090,1667,1323,1716))]
    placements=[(1480,55),(1542,55),(1604,55),(1666,52)]
    provenance=[]
    for (protein,mass,box),(y,h) in zip(source_rows,placements):
        actual=tuple(int(round(v*(im.width/1376 if i%2==0 else im.height/1786)))
                     for i,v in enumerate(box))
        crop=im.crop(actual)
        name='reference_blot_'+protein+'.png'
        crop.save(BASE/'assets'/name)
        ax=axes(fig,1090,y,234,h,name='J_'+protein,off=True)
        ax.imshow(crop,aspect='auto',interpolation='none',extent=(0,1,0,1))
        ax.add_patch(Rectangle((0,0),1,1,transform=ax.transAxes,fill=False,
                              edgecolor=INK,lw=.9,clip_on=False))
        text(fig,1080,y+h/2,protein,size=23,ha='right',fontweight='bold')
        text(fig,1331,y+h/2,str(mass),size=23,fontweight='bold')
        provenance.append({'protein':protein,'source_asset':'assets/reference.png',
             'source_size_px':list(im.size),'crop_box_px_left_top_right_bottom':list(actual),
             'output_asset':'assets/'+name,'processing':'rectangular crop only; no image enhancements',
             'evidence_status':'supplied reference-image asset; not new experimental evidence'})
    for x,label in [(1117,'Vector'),(1179,'OE'),(1235,'Vector'),(1297,'OE')]:
        text(fig,x,1450,label,size=23,rotation=46,ha='center',fontweight='bold')
    text(fig,1331,1466,'kDa',size=22,fontweight='bold')
    text(fig,1149,1736,'786-O',size=23,ha='center',fontweight='bold')
    text(fig,1267,1736,'OS-RC-2',size=23,ha='center',fontweight='bold')
    (BASE/'assets'/'blot_crop_provenance.json').write_text(
        json.dumps({'source':'user-supplied reference figure',
                    'policy':'No synthetic blot generation. Original pixels retained without enhancement.',
                    'crops':provenance},ensure_ascii=False,indent=2),encoding='utf-8')


def draw_promoter_and_blot(fig):
    _schematic(fig)
    _reporter(fig)
    _blot(fig)


if __name__=='__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from layout import style,WIDTH_MM,HEIGHT_MM
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_promoter_and_blot(fig)
    fig.savefig(BASE/'promoter_blot_preview.png',dpi=W/(WIDTH_MM/25.4))
    plt.close(fig)
