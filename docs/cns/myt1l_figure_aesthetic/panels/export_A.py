"""Panel A · 胚胎脑细胞核分离与分池
点云、图标及数值来自参考图或模拟数据。红色标记仅作排版示例。 仅供版式参考。
修改位置见 样本图标、反应板与条形码。source_data/reference.png。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_A.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_a import (FancyArrowPatch, Image, MplPath, PT, Rectangle, _ASSET_DIR, _CROPS, _curve_arrow, _plate, _prepare_assets, canvas_axis, text)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_a.py · L101–145
def draw_panel_a(fig):
    source = _prepare_assets()
    ax = canvas_axis(fig, (35, 17, 853, 274), 'A_split_pool_schematic')
    for name, (x0,y0,x1,y1) in _CROPS.items():
        ax.imshow(Image.open(_ASSET_DIR / f'{name}.png'),
                  extent=(x0,x1,y1,y0), interpolation='lanczos',zorder=1)

    text(fig,139,237,'E14 forebrain',22,ha='center')
    text(fig,139,265,r'WT, Myt1l$^{+/-}$, Myt1l$^{-/-}$',20.5,ha='center')
    text(fig,263,118,'Nuclei',22)
    ax.add_patch(FancyArrowPatch((276,133),(316,133),arrowstyle='->',
                               mutation_scale=14*PT,linewidth=2.2*PT,color='#252525'))

    _plate(ax,source,337,82,12,8,337)
    _plate(ax,source,514,82,24,16,514)
    _plate(ax,source,691,82,12,8,691)
    _curve_arrow(ax,438,556)
    _curve_arrow(ax,630,748)
    text(fig,499,28,'Pool and split',22,ha='center')
    text(fig,691,28,'Pool and split',22,ha='center')
    text(fig,410,207,'RT BC (96)',22,ha='center',color='#4d438c')
    text(fig,587,207,'Lig BC (384)',22,ha='center',color='#10a264')
    text(fig,766,207,'PCR BC (96)',22,ha='center',color='#744090')

    path = MplPath([(849,132),(870,132),(870,267),(834,267)],
                   [MplPath.MOVETO,MplPath.LINETO,MplPath.LINETO,MplPath.LINETO])
    ax.add_patch(FancyArrowPatch(path=path,arrowstyle='-|>',mutation_scale=14*PT,
                               color='#252525',linewidth=2.7*PT,joinstyle='miter'))

    blocks = [
        (357,24,'P5','#b9b9b9'), (381,23,'i5','#f7b73b'),
        (404,60,'TruseqR1','#ed0093'), (464,44,'Lig BC','#00a44a'),
        (508,52,'Linker','#242424'), (560,43,'UMI','#ec3e38'),
        (603,40,'RT BC','#38318b'),
        (701,66,'NexteraR2','#00b4df'), (767,23,'i7','#6f308d'),
        (790,24,'P7','#b9b9b9'),
    ]
    for x,w,label,color in blocks:
        for y in [255,268]:
            ax.add_patch(Rectangle((x,y),w,11,facecolor=color,
                                   edgecolor='#656565',linewidth=.7*PT))
        text(fig,x+w/2,246,label,13.2,ha='center',color=color)
    text(fig,672,261,'TTTT...',11.8,ha='center',fontfamily='DejaVu Sans Mono',color='#6b6b6b')
    text(fig,672,274,'AAAA...',11.8,ha='center',fontfamily='DejaVu Sans Mono',color='#6b6b6b')
    return ax

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_panel_a(fig)
    (letter, x, y) = ('A', 0, 0)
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
        fig.savefig(out / f"panel_A.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
