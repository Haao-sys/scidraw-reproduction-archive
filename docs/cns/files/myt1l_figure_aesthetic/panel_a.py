"""Panel A: editable split-pool workflow with two credited reference crops.

The embryo and isolation tube retain the supplied reference's illustration.
All labels, arrows, plate bodies, wells, and barcode segments are live vectors.
Well fills reproduce visual sampling of the reference, not sequencing data.
"""
from pathlib import Path
import json
import numpy as np
from PIL import Image
from matplotlib.patches import FancyBboxPatch, Rectangle, Polygon, Circle, FancyArrowPatch
from matplotlib.path import Path as MplPath

from layout import BASE, W, H, PT, canvas_axis, text


_ASSET_DIR = BASE / 'source_data' / 'panel_a_assets'
_CROPS = {
    'embryo': (85, 54, 194, 218),
    'isolation_tube': (223, 52, 265, 195),
}


def _prepare_assets():
    """Generate reproducible illustration crops from the supplied reference."""
    _ASSET_DIR.mkdir(parents=True, exist_ok=True)
    source = Image.open(BASE / 'source_data' / 'reference.png').convert('RGB')
    sx, sy = source.width / W, source.height / H
    entries = []
    for name, box in _CROPS.items():
        pixel_box = tuple(int(round(v * (sx if i % 2 == 0 else sy)))
                          for i, v in enumerate(box))
        destination = _ASSET_DIR / f'{name}.png'
        if not destination.exists():
            source.crop(pixel_box).save(destination)
        entries.append({'asset': str(destination.relative_to(BASE)),
                        'design_box_xyxy': list(box),
                        'source_box_xyxy': list(pixel_box)})
    manifest = {
        'source': 'source_data/reference.png',
        'source_description': 'User-supplied Figure screenshot, 2000 x 1885 pixels.',
        'use': 'Reference-derived decorative illustrations only; not original experimental data.',
        'editable_elements': ['all text', 'arrows', 'plate geometry', 'well discs', 'DNA barcode segments'],
        'well_color_note': 'Well colors visually sampled from reference; no molecular barcode identities are inferred.',
        'assets': entries,
    }
    (_ASSET_DIR / 'provenance.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    return source


def _well_color(source, x, y):
    """Take the saturated local interior color, excluding well outlines."""
    ix, iy = int(round(x * source.width / W)), int(round(y * source.height / H))
    region = np.asarray(source.crop((ix-2, iy-2, ix+3, iy+3))).reshape(-1, 3).astype(float)
    sat = region.max(axis=1) - region.min(axis=1)
    usable = region[(sat > 25) & (region.mean(axis=1) < 225)]
    if len(usable) < 2:
        usable = region
    return np.clip(np.median(usable, axis=0) / 255., 0, 1)


def _plate(ax, source, x, y, columns, rows, sampling_x):
    w, h = 146., 106.
    # Thin bevels and a pale acrylic tray reproduce the visual hierarchy.
    ax.add_patch(Polygon([(x+3,y+2),(x+w-2,y+2),(x+w+2,y+5),(x+w+2,y+h-1),
                          (x+w-1,y+h+2),(x+3,y+h+2)],
                         closed=True, facecolor='#dce7e9', edgecolor='#bdcdd0',
                         linewidth=.7*PT, zorder=2))
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=2.2',
                              facecolor='#eaf2f2',edgecolor='#c5d7da',linewidth=.8*PT,zorder=3))
    ax.add_patch(Rectangle((x+5,y+5),w-10,h-10,facecolor='#e4eceb',
                           edgecolor='#f6fafa',linewidth=.8*PT,zorder=4))
    if columns == 12:
        xs = np.linspace(x+17, x+132, columns)
        ys = np.linspace(y+16.5, y+91, rows)
        radius = 4.55
    else:
        xs = np.linspace(x+11, x+135, columns)
        ys = np.linspace(y+13, y+93, rows)
        radius = 1.83
    for i, yy in enumerate(ys):
        for j, xx in enumerate(xs):
            # Preserve the source's irregular but balanced categorical pattern.
            color = _well_color(source, sampling_x + (xx-x), yy)
            ax.add_patch(Circle((xx,yy), radius, facecolor=color,
                               edgecolor='#607b82',linewidth=.32*PT,zorder=6))
    # Small row/column index strokes stay subordinate to the colorful wells.
    for xx in xs:
        ax.plot([xx,xx],[y+8,y+10.1],color='#8ea6ab',lw=.5*PT,zorder=5)
    for yy in ys:
        ax.plot([x+6,x+7.8],[yy,yy],color='#8ea6ab',lw=.5*PT,zorder=5)


def _curve_arrow(ax, x0, x1, y=65, control_y=18):
    path = MplPath([(x0,y),((x0+x1)/2,control_y),(x1,y)],
                   [MplPath.MOVETO,MplPath.CURVE3,MplPath.CURVE3])
    ax.add_patch(FancyArrowPatch(path=path,arrowstyle='-|>',mutation_scale=17*PT,
                               linewidth=2.9*PT,color='#252525',zorder=10))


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


if __name__ == '__main__':
    import matplotlib.pyplot as plt
    from layout import WIDTH_MM, HEIGHT_MM, style
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_panel_a(fig)
    fig.savefig(BASE/'panel_a_preview.png',dpi=350)
    plt.close(fig)
