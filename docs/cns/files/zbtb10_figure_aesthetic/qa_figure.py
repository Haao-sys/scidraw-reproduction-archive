"""Inspect exports and create review contact sheets using Python only."""
import json
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from PIL import Image, ImageOps, ImageDraw, ImageFont
import fitz
from Fig1 import build_figure
from layout import BASE,W,H,WIDTH_MM,HEIGHT_MM

PANEL_BOXES={
 'A':(0,0,465,475),'B':(470,0,1376,748),'C':(0,480,420,1320),
 'DE':(485,714,1370,985),'FGH':(425,970,1376,1387),
 'I':(0,1370,977,1771),'J':(980,1410,1376,1760),
}


def main():
    import matplotlib.pyplot as plt
    target=BASE/'qa'
    target.mkdir(exist_ok=True)
    preview=Image.open(BASE/'Fig1_preview.png').convert('RGB')
    ref=Image.open(BASE/'assets'/'reference.png').convert('RGB')
    ref=ref.resize(preview.size,Image.Resampling.LANCZOS)
    with fitz.open(BASE/'Fig1.pdf') as pdf:
        page=pdf[0]
        pix=page.get_pixmap(matrix=fitz.Matrix(W/page.rect.width,W/page.rect.width),alpha=False)
        pdf_image=Image.frombytes('RGB',[pix.width,pix.height],pix.samples)
        pdf_image.save(target/'Fig1_pdf_render.png')
        pdf_text=page.get_text()
        pdf_meta={'page_count':len(pdf),'page_points':[page.rect.width,page.rect.height],
                  'extractable_text_characters':len(pdf_text),
                  'fonts':[{ 'basefont':f[3],'type':f[2]} for f in page.get_fonts()]}
    try:font=ImageFont.truetype('arial.ttf',22)
    except OSError:font=ImageFont.load_default()
    comparison=Image.new('RGB',(preview.width*2,preview.height+42),'#F7F7F7')
    draw=ImageDraw.Draw(comparison)
    draw.text((22,9),'SUPPLIED REFERENCE',fill='#111111',font=font)
    draw.text((preview.width+22,9),'AESTHETIC RECONSTRUCTION / DEMONSTRATION',fill='#111111',font=font)
    comparison.paste(ref,(0,42));comparison.paste(preview,(preview.width,42))
    comparison.save(target/'reference_vs_reconstruction.png')
    for panel,box in PANEL_BOXES.items():
        recon=preview.crop(box)
        source=ref.crop(box)
        sheet=Image.new('RGB',(recon.width*2,recon.height+34),'white')
        d=ImageDraw.Draw(sheet)
        d.text((8,5),'REFERENCE',fill='black',font=font)
        d.text((recon.width+8,5),'RECONSTRUCTION',fill='black',font=font)
        sheet.paste(source,(0,34));sheet.paste(recon,(recon.width,34))
        sheet.save(target/f'panel_{panel}.png')
    fig=build_figure()
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    fw,fh=fig.bbox.width,fig.bbox.height
    out=[]
    for artist in fig.findobj():
        if not hasattr(artist,'get_text') or not artist.get_visible() or not artist.get_text():continue
        try:b=artist.get_window_extent(renderer)
        except Exception:continue
        if b.x0<-.7 or b.y0<-.7 or b.x1>fw+.7 or b.y1>fh+.7:
            out.append({'text':artist.get_text(),'bbox_display_px':list(b.bounds)})
    plt.close(fig)
    svg=ET.parse(BASE/'Fig1.svg').getroot()
    ns={'s':'http://www.w3.org/2000/svg'}
    svg_text_count=len(svg.findall('.//s:text',ns))
    svg_image_count=len(svg.findall('.//s:image',ns))
    manifest=json.loads((BASE/'figure_manifest.json').read_text(encoding='utf-8'))
    crops=json.loads((BASE/'assets'/'blot_crop_provenance.json').read_text(encoding='utf-8'))
    raw=Image.open(BASE/'assets'/'reference.png')
    crop_checks=[]
    for item in crops['crops']:
        expected=np.asarray(raw.crop(item['crop_box_px_left_top_right_bottom']))
        actual=np.asarray(Image.open(BASE/item['output_asset']))
        crop_checks.append({'protein':item['protein'],'original_pixels_unchanged':bool(np.array_equal(expected,actual))})
    raster={}
    for name in ['Fig1.png','Fig1.tiff','Fig1_preview.png']:
        with Image.open(BASE/name) as im:
            dpi=im.info.get('dpi')
            raster[name]={'size_px':list(im.size),'dpi':[float(v) for v in dpi] if dpi else None,
                          'bytes':(BASE/name).stat().st_size}
    checks={
      'exports_exist':all((BASE/f'Fig1.{ext}').is_file() for ext in ['pdf','svg','png','tiff']),
      'no_matplotlib_warnings':not manifest['warnings'],
      'no_text_outside_canvas':not out,
      'svg_editable_text':svg_text_count>100,
      'pdf_extractable_text':len(pdf_text)>1000,
      'blot_crops_preserve_original_pixels':all(x['original_pixels_unchanged'] for x in crop_checks),
      'reference_aspect_ratio_preserved':abs(W/H-1925/2500)<1e-6,
    }
    report={'status':'PASS' if all(checks.values()) else 'REVIEW_REQUIRED',
      'checks':checks,'canvas_mm':[WIDTH_MM,HEIGHT_MM],'pdf':pdf_meta,
      'svg':{'editable_text_nodes':svg_text_count,'raster_image_nodes':svg_image_count},
      'raster_exports':raster,'out_of_canvas_text':out,'blot_crop_integrity':crop_checks,
      'visual_review':'Full page and individual panel comparisons required; contact sheets saved in qa/.',
      'statistical_status':'Demonstration arrays; source p-value labels are not calculated statistics.',
      'limitations':['No original experimental raw data.','Heatmaps and point clouds are synthetic style demonstrations.',
                     'J retains reference image pixels and is not new evidence.',
                     'Raster content has no internal vector editability.']}
    (BASE/'qa_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'status':report['status'],'checks':checks,'out_of_canvas_text':out},ensure_ascii=False,indent=2))


if __name__=='__main__':main()
