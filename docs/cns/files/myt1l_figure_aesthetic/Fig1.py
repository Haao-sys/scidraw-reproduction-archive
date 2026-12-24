"""Recreate the supplied A-J figure aesthetics; image-derived and example data.

Run main() to export the fixed-layout figure. Import has no export side effects.
All display sampling/illustrative quantities are documented in source_data.
"""
from pathlib import Path
import os
import json
import warnings
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from layout import BASE, W,H,WIDTH_MM,HEIGHT_MM,style,panel

def build_figure():
    from panel_a import draw_panel_a
    from panel_qc import draw_panel_b,draw_panel_d,draw_panel_e
    from panel_j import draw_panel_j
    from panel_embeddings import draw_embeddings
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_panel_a(fig);draw_panel_b(fig);draw_panel_d(fig);draw_panel_e(fig)
    data=draw_embeddings(fig);draw_panel_j(fig)
    for letter,x,y in [('A',0,0),('B',901,0),('C',0,338),('D',530,338),
                       ('E',530,518),('F',530,657),('G',758,338),('H',1310,338),
                       ('I',1310,594),('J',16,885)]:
        panel(fig,letter,x,y)
    return fig,data

def main():
    fig,data=build_figure()
    previous=Path.cwd()
    try:
        os.chdir(BASE)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            fig.savefig('Fig1.pdf',dpi=600,metadata={'Title':'Myt1l reference figure aesthetic reconstruction',
                'Subject':'Image-derived display geometry and illustrative numbers; not original research data.'})
            fig.savefig('Fig1.svg',dpi=600)
            fig.savefig('Fig1.png',dpi=600)
            fig.savefig('Fig1.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
            fig.savefig('Fig1_preview.png',dpi=2000/(WIDTH_MM/25.4))
            report={'canvas_mm':[WIDTH_MM,HEIGHT_MM],'reference_pixels':[2000,1885],
              'display_points':len(data['xy']),'axis_count':len(fig.axes),
              'axes':{ax.get_label():list(ax.get_position().bounds) for ax in fig.axes if ax.get_label()},
              'data_status':'Image-derived display samples and illustrative/visually estimated quantities; not empirical measurements.',
              'warnings':sorted(set(str(w.message) for w in caught))}
            (BASE/'figure_manifest.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    finally:
        os.chdir(previous);plt.close(fig)
    print('Exported Fig1: PDF, SVG, 600 dpi PNG/TIFF, preview.')

if __name__=='__main__':main()
