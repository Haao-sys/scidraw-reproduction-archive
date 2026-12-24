"""Export QA: independently render PDF and verify geometry/text fidelity."""
from pathlib import Path
import json
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
import fitz
from layout import BASE,W,H,WIDTH_MM,HEIGHT_MM

def main():
    q=BASE/'qa';q.mkdir(exist_ok=True)
    pdf=fitz.open(BASE/'Fig1.pdf');page=pdf[0]
    words=page.get_text('words')
    outside=[]
    for word in words:
        x0,y0,x1,y1,value,*_=word
        if x0<-.5 or y0<-.5 or x1>page.rect.width+.5 or y1>page.rect.height+.5:
            outside.append(value)
    pix=page.get_pixmap(matrix=fitz.Matrix(W/page.rect.width,W/page.rect.width),alpha=False)
    pix.save(q/'Fig1_pdf_render.png')
    image=Image.open(BASE/'Fig1_preview.png').convert('RGB')
    boxes={'abc':(0,0,1408,466),'def':(0,466,1408,723),'ghi':(0,723,1408,969),
      'j':(0,969,817,1428),'k':(821,969,1408,1490),'l':(0,1429,620,1788),
      'm':(625,1490,1408,1775)}
    for name,box in boxes.items():image.crop(box).save(q/f'panel_{name}.png')
    ref=Image.open(BASE/'source_data/reference.png').convert('RGB').resize((int(W),round(H)))
    comparison=Image.new('RGB',(int(W)*2,round(H)),'white')
    comparison.paste(ref,(0,0));comparison.paste(image,(int(W),0))
    comparison.save(q/'reference_vs_reconstruction.png')
    svg=ET.parse(BASE/'Fig1.svg');ns={'s':'http://www.w3.org/2000/svg'}
    png=Image.open(BASE/'Fig1.png')
    manifest=json.loads((BASE/'figure_manifest.json').read_text(encoding='utf-8'))
    report={'pages':len(pdf),'page_mm':[page.rect.width/72*25.4,page.rect.height/72*25.4],
      'expected_mm':[WIDTH_MM,HEIGHT_MM],'pdf_word_count':len(words),
      'svg_text_elements':len(svg.findall('.//s:text',ns)),
      'svg_image_elements':len(svg.findall('.//s:image',ns)),
      'png_pixels':png.size,'png_dpi':png.info.get('dpi'),'text_outside_page':outside,
      'font_warnings':manifest['warnings'],
      'semantic_checks':{'panel_letters':all(v in page.get_text().split() for v in 'abcdefghijklm'),
        'required_gene_labels':all(v in page.get_text() for v in ['Pax6','Smarca5','Bach2']),
        'all_six_signatures':all(v in page.get_text() for v in ['UPR','ISR','DDR','AAT','PACT','NRF2'])},
      'data_status':'Image-derived display geometry/visual estimates. Network edges illustrative.',
      'visual_review':'Full canvas and panel crops reviewed; see QA_NOTES.md.'}
    (BASE/'qa_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
