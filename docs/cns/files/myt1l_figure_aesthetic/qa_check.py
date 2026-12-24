from pathlib import Path
from PIL import Image
import fitz, json, re, xml.etree.ElementTree as ET
base=Path('.')
report={}
for name in ['Fig1.png','Fig1.tiff','Fig1_preview.png']:
    im=Image.open(base/name)
    dpi=im.info.get('dpi')
    report[name]={'size_px':list(im.size),'mode':im.mode,'dpi':[float(v) for v in dpi] if dpi else None}
pdf=fitz.open(base/'Fig1.pdf'); page=pdf[0]; report['Fig1.pdf']={'pages':len(pdf),'size_pt':[round(page.rect.width,3),round(page.rect.height,3)]}
pix=page.get_pixmap(matrix=fitz.Matrix(1.2,1.2),alpha=False)
pix.save(base/'source_data/PDF_render_QA.png')
root=ET.parse(base/'Fig1.svg').getroot();
texts=[]
for el in root.iter():
    if el.tag.endswith('}text') and (el.text or '').strip(): texts.append((el.text or '').strip())
report['Fig1.svg']={'root':root.tag,'text_elements':len(texts),'contains_panel_labels':all(x in ''.join(texts) for x in 'ABCDEFGHIJ'),'contains_editable_text':len(texts)>50}
# fixed canvas / sanity assertions
report['assertions']={'ratio_ok':abs((report['Fig1.png']['size_px'][0]/report['Fig1.png']['size_px'][1])-(2000/1885))<0.002,'pdf_page_count_ok':len(pdf)==1,'svg_text_ok':len(texts)>50}
(base/'qa_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
if not all(report['assertions'].values()): raise SystemExit(2)
