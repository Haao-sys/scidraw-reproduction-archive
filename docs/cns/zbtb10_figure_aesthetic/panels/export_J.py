"""Panel J · 铁死亡相关蛋白条带
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 参考条带图位、蛋白名称和分子量。assets/reference.png。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_J.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_promoter import (BASE, INK, Image, Rectangle, axes, json, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_promoter.py · L130–165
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

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    _blot(fig)
    (letter, x, y) = ('J', 989, 1424)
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
        fig.savefig(out / f"panel_J.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
