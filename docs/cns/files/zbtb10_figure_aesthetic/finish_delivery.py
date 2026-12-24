"""Record observed Tavotto state and package reproducible deliverables."""
import json
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from layout import BASE


def main():
    handoff=BASE/'tavottofile'/'handoff.json'
    if handoff.exists():
        value=json.loads(handoff.read_text(encoding='utf-8'))
        value['ui_verified']=True
        value['ui_verification']={
            'app':'Tavotto 0.18.0','project':'zbtb10_figure_aesthetic',
            'figure':'Fig1','element_tree_count':557,
            'observed':['Correct project and Fig1 title','183 × 237.7 mm figure dimensions',
                        'Rendered reference blot crop and other panels',
                        'Element tree exposes text, axes, scatter series, bars, shapes and images'],
            'scope':'Rendering and recognition verified; individual edit operations were not exercised.',
        }
        value['note']='Tavotto 已打开 Fig1，已核对图名、画布尺寸、渲染及 557 个已识别图元；未逐项验证修改操作。'
        handoff.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    report=BASE/'qa_report.json'
    qa=json.loads(report.read_text(encoding='utf-8'))
    qa['visual_review']='Full-page PDF rendering and A/B/C/DE/FGH/I/J contact sheets inspected. Sequence column alignment corrected; no blocking overlaps remain.'
    report.write_text(json.dumps(qa,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    archive=BASE.with_suffix('.zip')
    omitted={'__pycache__','_de_preview.png','promoter_blot_preview.png','validation_preview.png'}
    with ZipFile(archive,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(BASE.rglob('*')):
            if p.is_file() and not any(part in omitted for part in p.relative_to(BASE).parts):
                z.write(p,Path(BASE.name)/p.relative_to(BASE))
    with ZipFile(archive) as z:
        bad=z.testzip()
        if bad:raise RuntimeError('Archive integrity failure: '+bad)
        print(json.dumps({'archive':str(archive),'files':len(z.namelist()),'bytes':archive.stat().st_size},ensure_ascii=False))


if __name__=='__main__':main()
