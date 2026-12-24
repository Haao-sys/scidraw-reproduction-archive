"""Inspect export dimensions, editable text, warnings and label bounds."""
from pathlib import Path
import json,xml.etree.ElementTree as ET
import numpy as np
import fitz
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Fig1 import build_figure
from layout import BASE,WIDTH_MM,HEIGHT_MM

def main():
    report={'exports':{},'checks':{}}
    for name in ['Fig1.png','Fig1.tiff','Fig1_preview.png']:
        im=Image.open(BASE/name)
        report['exports'][name]={'size_px':list(im.size),'dpi':[float(v) for v in im.info.get('dpi',(0,0))]}
    doc=fitz.open(BASE/'Fig1.pdf');page=doc[0]
    pdftext=page.get_text()
    report['exports']['Fig1.pdf']={'pages':len(doc),'size_pt':[page.rect.width,page.rect.height],
        'extracted_text_characters':len(pdftext)}
    page.get_pixmap(matrix=fitz.Matrix(2000/page.rect.width,2000/page.rect.width),alpha=False).save(BASE/'qa/PDF_render.png')
    root=ET.parse(BASE/'Fig1.svg').getroot()
    texts=[e.text for e in root.iter() if e.tag.endswith('}text') and e.text]
    report['exports']['Fig1.svg']={'editable_text_nodes':len(texts)}
    fig=build_figure();fig.set_dpi(150);fig.canvas.draw();renderer=fig.canvas.get_renderer()
    alltexts=list(fig.texts)
    for ax in fig.axes:
        if ax.axison:
            alltexts += [ax.title,ax.xaxis.label,ax.yaxis.label]+ax.get_xticklabels()+ax.get_yticklabels()+list(ax.texts)
    width,height=fig.get_size_inches()*fig.dpi
    out=[]
    for t in alltexts:
        if not t.get_visible() or not t.get_text():continue
        bb=t.get_window_extent(renderer)
        if bb.x0 < -2 or bb.y0 < -2 or bb.x1 > width+2 or bb.y1 > height+2:
            out.append({'text':t.get_text(),'bbox_px':list(bb.extents)})
    report['text_outside_canvas']=out
    plt.close(fig)
    manifest=json.loads((BASE/'figure_manifest.json').read_text(encoding='utf-8'))
    report['render_warnings']=manifest['warnings']
    w,h=report['exports']['Fig1_preview.png']['size_px']
    report['checks']={'reference_ratio':abs(w/h-2000/1882)<.002,
        'single_pdf_page':len(doc)==1,'pdf_text_extractable':len(pdftext)>1500,
        'svg_text_editable':len(texts)>100,'no_export_warnings':not manifest['warnings'],
        'no_labels_outside_canvas':not out,
        '600dpi_png':abs(report['exports']['Fig1.png']['dpi'][0]-600)<1}
    im=Image.open(BASE/'Fig1_preview.png')
    for name,box in {'A':(0,0,605,670),'B':(587,0,2000,710),'C':(0,700,930,1265),
        'D':(944,701,2000,1330),'E':(0,1275,767,1882),'F':(783,1275,1457,1882),
        'G':(1457,1320,1950,1882)}.items():
        im.crop(box).save(BASE/f'qa/panel_{name}.png')
    (BASE/'qa_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))
    if not all(report['checks'].values()):raise SystemExit(2)

if __name__=='__main__':main()
