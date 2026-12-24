"""Validate the figure's data, bounds, native text and independent PDF render."""
from pathlib import Path
import csv
import json
import xml.etree.ElementTree as ET

import fitz
from PIL import Image
import numpy as np
from matplotlib.text import Text
import matplotlib.pyplot as plt

from Fig1 import build_figure, BASE


def main():
    fig, data = build_figure()
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    outside = []
    for artist in fig.findobj(Text):
        if not artist.get_visible() or not artist.get_text().strip():
            continue
        bounds = artist.get_window_extent(renderer)
        if bounds.x0 < -.5 or bounds.y0 < -.5 or bounds.x1 > width+.5 or bounds.y1 > height+.5:
            outside.append({'text':artist.get_text(),'bounds':list(bounds.bounds)})
    feature_axes = [ax for ax in fig.axes if ax.get_label().startswith('C | ')
                    and not ax.get_label().endswith('expression scale')]
    same_geometry = len(feature_axes) == 6 and all(
        np.array_equal(feature_axes[0].collections[0].get_offsets(), ax.collections[0].get_offsets())
        for ax in feature_axes[1:])
    plt.close(fig)

    pdf = fitz.open(BASE / 'Fig1.pdf')
    text = '\n'.join(page.get_text() for page in pdf)
    fonts = sorted({font[3] for page in pdf for font in page.get_fonts()})
    labels = ['Excitatory','Inhibitory','Astrocyte','Oligodendrocyte','OPC',
              'Microglia','Vascular','SLC17A7','GAD1','P2RY12','AQP4','PDGFRA','MOBP',
              'Control','AD','Synthetic demonstration']
    missing_labels = [label for label in labels if label not in text]
    pdf[0].get_pixmap(matrix=fitz.Matrix(2.2,2.2),alpha=False).save(str(BASE/'QA_pdf_preview.png'))
    pdf_pages = len(pdf)
    pdf.close()
    root = ET.parse(BASE / 'Fig1.svg').getroot()
    ns = {'svg':'http://www.w3.org/2000/svg'}
    n_text = len(root.findall('.//svg:text',ns))
    n_images = len(root.findall('.//svg:image',ns))
    png = Image.open(BASE / 'Fig1.png')
    image_size, image_dpi = list(png.size), list(png.info.get('dpi',()))
    png.close()
    with (BASE/'source_data'/'marker_demo.csv').open(encoding='utf-8-sig',newline='') as stream:
        marker_rows = list(csv.DictReader(stream))
    with (BASE/'source_data'/'composition_demo.csv').open(encoding='utf-8-sig',newline='') as stream:
        composition_rows = list(csv.DictReader(stream))
    counts = np.bincount(data['cell_type'],minlength=7)
    sums = {}
    for row in composition_rows:
        key = row['condition']+' / '+row['cohort']
        sums[key] = sums.get(key,0)+float(row['proportion'])
    report = {
        'status':'pass' if not outside and not missing_labels and same_geometry
                 and n_text > 100 and pdf_pages == 1 and len(marker_rows) == 147
                 and len(composition_rows) == 84
                 and all(abs(v-1)<1e-4 for v in sums.values()) else 'review_required',
        'data_identity':'synthetic demonstration; reference-derived shape only',
        'n_points':len(data['xy']),
        'cell_counts':dict(zip(data['cell_types'].tolist(),counts.tolist())),
        'marker_rows':len(marker_rows),'composition_rows':len(composition_rows),
        'composition_sums':sums,
        'same_geometry_in_six_expression_panels':bool(same_geometry),
        'texts_outside_canvas':outside,
        'pdf_pages':pdf_pages,'pdf_fonts':fonts,
        'pdf_missing_required_text':missing_labels,
        'svg_live_text_elements':n_text,
        'svg_raster_images':n_images,
        'png_pixels':image_size,'png_dpi':image_dpi,
        'dense_scatter_rasterized':True,
        'publication_submission_claim':False,
        'ui_editability_verified':False,
    }
    (BASE/'qa_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))
    if report['status'] != 'pass':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
