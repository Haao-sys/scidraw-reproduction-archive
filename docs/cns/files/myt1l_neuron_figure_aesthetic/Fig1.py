"""A–G figure aesthetic reconstruction. Display estimates are not research data."""
from pathlib import Path
import os,json,warnings
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from layout import BASE,WIDTH_MM,HEIGHT_MM,style,panel

def build_figure():
    from panel_embeddings import load_geometry,draw_panel_a,draw_panel_e
    from panel_b import draw_panel_b
    from panel_go import draw_panel_c,draw_panel_d
    from panel_trajectory import draw_panel_f,draw_panel_g
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    data=load_geometry()
    draw_panel_a(fig,data);draw_panel_b(fig);draw_panel_c(fig);draw_panel_d(fig)
    draw_panel_e(fig,data);draw_panel_f(fig);draw_panel_g(fig)
    for letter,x,y in [('A',0,0),('B',480,0),('C',0,578),('D',774,578),
                       ('E',0,1050),('F',645,1050),('G',1195,1086)]:
        panel(fig,letter,x,y)
    return fig

def main():
    if not (BASE/'source_data/display_geometry.npz').exists():
        from prepare_geometry import main as prepare
        prepare()
    fig=build_figure();previous=Path.cwd()
    try:
        os.chdir(BASE)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            fig.savefig('Fig1.pdf',dpi=600,metadata={'Title':'Neuron atlas A–G aesthetic reconstruction',
                'Subject':'Reference-image display geometry and visually estimated data; not original research measurements.'})
            fig.savefig('Fig1.svg',dpi=600)
            fig.savefig('Fig1.png',dpi=600)
            fig.savefig('Fig1.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
            fig.savefig('Fig1_preview.png',dpi=2000/(WIDTH_MM/25.4))
            report={'canvas_mm':[WIDTH_MM,HEIGHT_MM],'reference_pixels':[2000,1882],
                'axis_count':len(fig.axes),'data_status':'Reference-derived display estimates, no original observations.',
                'warnings':sorted(set(str(w.message) for w in caught)),
                'axes':{a.get_label():list(a.get_position().bounds) for a in fig.axes if a.get_label()}}
            (BASE/'figure_manifest.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    finally:
        os.chdir(previous);plt.close(fig)
    print('Exported Fig1 PDF, SVG, 600 dpi PNG/TIFF and 2000 px preview.')

if __name__=='__main__':main()
