"""Check the actual exports and text layout; does not alter the figure."""
from pathlib import Path
import json
import xml.etree.ElementTree as ET

import fitz
from PIL import Image
from matplotlib.text import Text
import matplotlib.pyplot as plt

from Fig1 import build_figure, load_inputs, PANEL_IDS


BASE = Path(__file__).resolve().parent


def main():
    fig = build_figure()
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes, outside, overlaps = [], [], []
    for obj in fig.findobj(match=Text):
        if not obj.get_visible() or not obj.get_text().strip():
            continue
        bbox = obj.get_window_extent(renderer)
        record = {'text': obj.get_text(), 'gid': obj.get_gid(),
                  'bbox': [round(float(v), 3) for v in bbox.bounds]}
        boxes.append((obj, bbox, record))
        if (bbox.x0 < -.5 or bbox.y0 < -.5 or
                bbox.x1 > fig.bbox.width + .5 or
                bbox.y1 > fig.bbox.height + .5):
            outside.append(record)
    for index, (obj, bbox, record) in enumerate(boxes):
        for other, other_bbox, other_record in boxes[index + 1:]:
            if bbox.overlaps(other_bbox):
                overlaps.append([record['text'], other_record['text']])
    style, panels, _, traces = load_inputs()
    svg = ET.parse(BASE / 'Fig1.svg')
    svg_ns = '{http://www.w3.org/2000/svg}'
    svg_texts = list(svg.iter(svg_ns + 'text'))
    svg_images = list(svg.iter(svg_ns + 'image'))
    meshes = [obj for obj in svg.iter(svg_ns + 'g')
              if obj.attrib.get('id', '').startswith('QuadMesh_')]
    mesh_cells = [len(list(obj.iter(svg_ns + 'path'))) for obj in meshes]
    with fitz.open(BASE / 'Fig1.pdf') as pdf:
        pdf_text = '\n'.join(page.get_text() for page in pdf)
        pdf_size = list(pdf[0].rect)[2:]
        font_names = sorted({font[3] for page in pdf for font in page.get_fonts()})
        pdf_pages = len(pdf)
        pdf_images = sum(len(page.get_images()) for page in pdf)
    with Image.open(BASE / 'Fig1.png') as img:
        png_size = list(img.size)
    with Image.open(BASE / 'Fig1.tiff') as img:
        tiff_size = list(img.size)
    tree_panels = traces.get('panels', traces) if traces else {}
    report = {
        'data_identity': 'image-derived estimates; traced aesthetic dendrograms',
        'backend': 'Python / Matplotlib',
        'row_mode': style['row_mode'],
        'panel_shapes': {key: list(panels[key]['values'].shape) for key in PANEL_IDS},
        'heatmap_cells': sum(panels[key]['values'].size for key in PANEL_IDS),
        'tree_segment_counts': {key: len(tree_panels[key]['segments'])
                                for key in PANEL_IDS if key in tree_panels},
        'canvas_mm': [style['width_mm'], style['height_mm']],
        'pdf_pages': pdf_pages,
        'pdf_page_points': pdf_size,
        'pdf_text_extractable': all(label in pdf_text for label in
                                    ['Downregulated', 'Upregulated', 'LPIN3', 'CCNI2']),
        'pdf_fonts': font_names,
        'pdf_embedded_images': pdf_images,
        'svg_live_text_elements': len(svg_texts),
        'svg_embedded_images': len(svg_images),
        'svg_quadmesh_path_counts': mesh_cells,
        'png_pixels': png_size,
        'tiff_pixels': tiff_size,
        'off_canvas_text': outside,
        'text_bbox_overlaps': overlaps,
        'text_element_count_checked': len(boxes),
    }
    checks = [not outside, not overlaps, report['pdf_text_extractable'],
              len(svg_texts) > 100, not svg_images, not pdf_images,
              len(meshes) == 5, mesh_cells[:4] == [126] * 4,
              png_size == tiff_size, pdf_pages == 1]
    report['export_and_text_checks_pass'] = all(checks)
    (BASE / 'qa_report.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not all(checks):
        raise SystemExit('Export/layout check needs attention; see qa_report.json')


if __name__ == '__main__':
    main()
