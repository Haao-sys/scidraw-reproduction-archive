"""Reproduce the supplied A–J figure's visual style with design demonstration data.

Quantitative values are synthetic or reference-image display estimates. J uses
unaltered crops of the supplied blot image as reference artwork. This template
must not be treated as new experimental evidence.
"""
from pathlib import Path
import os
import json
import warnings
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from layout import BASE,W,H,WIDTH_MM,HEIGHT_MM,style,text,panel


def build_figure():
    from panel_discovery import draw_discovery
    from panel_overlap_track import draw_overlap_track
    from panel_validation import draw_validation
    from panel_promoter import draw_promoter_and_blot
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_discovery(fig)
    draw_overlap_track(fig)
    draw_validation(fig)
    draw_promoter_and_blot(fig)
    for letter,x,y in [('A',2,0),('B',472,0),('C',5,483),('D',496,717),
                       ('E',786,743),('F',433,974),('G',850,985),
                       ('H',1110,985),('I',12,1371),('J',989,1424)]:
        panel(fig,letter,x,y)
    text(fig,W/2,H-7,'AESTHETIC RECONSTRUCTION  |  DEMONSTRATION DATA  |  REFERENCE IMAGE CROP IN J',
         size=9,color='#777777',ha='center')
    return fig


def main():
    previous=Path.cwd()
    try:
        os.chdir(BASE)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            fig=build_figure()
            fig.savefig('Fig1.pdf',dpi=600,metadata={
                'Title':'ZBTB10 figure aesthetic reconstruction',
                'Subject':'Design demonstration data; statistical text is reference display content. Panel J is a supplied-image crop.'})
            fig.savefig('Fig1.svg',dpi=600)
            fig.savefig('Fig1.png',dpi=600)
            fig.savefig('Fig1.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
            fig.savefig('Fig1_preview.png',dpi=W/(WIDTH_MM/25.4))
            report={
                'canvas_mm':[WIDTH_MM,HEIGHT_MM],'logical_canvas':[W,H],
                'reference_size_px':[1925,2500],'backend':'Python / Matplotlib',
                'data_status':'Demonstration data and reference display annotations, not experimental evidence.',
                'image_status':'J: unaltered rectangular crops from the supplied figure.',
                'warnings':sorted(set(str(w.message) for w in caught)),
                'axes':{ax.get_label():list(ax.get_position().bounds) for ax in fig.axes if ax.get_label()},
            }
            (BASE/'figure_manifest.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
            plt.close(fig)
    finally:
        os.chdir(previous)
    print('Exported fixed-canvas PDF/SVG, 600 dpi PNG/TIFF, preview and manifest.')


if __name__=='__main__':
    main()
