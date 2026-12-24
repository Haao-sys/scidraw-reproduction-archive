"""Rebuild the supplied a–m visual aesthetic, using display estimates only."""
from pathlib import Path
import os,json,warnings
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from layout import BASE,W,H,WIDTH_MM,HEIGHT_MM,style,panel

def build_figure():
    from panel_top import draw_top
    from panel_violins import draw_violins
    from panel_bottom import draw_bottom
    from panel_network import draw_network
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_top(fig);draw_violins(fig);draw_bottom(fig);draw_network(fig)
    for letter,x,y in [('a',12,0),('b',412,0),('c',798,0),('d',4,475),
       ('e',474,469),('f',937,469),('g',4,728),('h',474,728),('i',937,728),
       ('j',5,972),('k',830,972),('l',40,1430),('m',632,1492)]:
        panel(fig,letter,x,y)
    return fig

def main():
    previous=Path.cwd()
    try:
        os.chdir(BASE)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            fig=build_figure()
            fig.savefig('Fig1.pdf',dpi=600,metadata={'Title':'ATF4 single-cell figure aesthetic reconstruction',
              'Subject':'Image-derived display geometry and visual estimates; not original experimental results.'})
            fig.savefig('Fig1.svg',dpi=600)
            fig.savefig('Fig1.png',dpi=600)
            fig.savefig('Fig1.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
            fig.savefig('Fig1_preview.png',dpi=W/(WIDTH_MM/25.4))
            report={'canvas_mm':[WIDTH_MM,HEIGHT_MM],'logical_canvas':[W,H],
              'backend':'Python / Matplotlib','reference_size':[2134,2710],
              'data_status':'Reference-image display geometry and visual estimates; network edges illustrative.',
              'warnings':sorted(set(str(w.message) for w in caught)),
              'axes':{ax.get_label():list(ax.get_position().bounds) for ax in fig.axes if ax.get_label()}}
            (BASE/'figure_manifest.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
            plt.close(fig)
    finally:os.chdir(previous)
    print('Exported fixed-canvas PDF/SVG, 600 dpi PNG/TIFF, preview and manifest.')

if __name__=='__main__':main()
