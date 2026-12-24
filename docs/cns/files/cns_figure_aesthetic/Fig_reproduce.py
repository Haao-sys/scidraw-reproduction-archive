"""Generate the revised D/E/F/G/H aesthetic study (synthetic source data)."""
from pathlib import Path
import os
import json
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'

from figure_layout import build_figure, audit_figure, LOGICAL_DPI

ROOT = Path(__file__).resolve().parent


def main():
    os.chdir(ROOT)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        fig = build_figure()
        report = audit_figure(fig)
        # Fixed canvas: never let tight-cropping change the reference proportions.
        fig.savefig('Figure_D_to_H.pdf', dpi=600)
        fig.savefig('Figure_D_to_H.svg', dpi=600)
        fig.savefig('Figure_D_to_H.png', dpi=600)
        fig.savefig('Figure_D_to_H.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
        fig.savefig('Figure_D_to_H_preview.png', dpi=LOGICAL_DPI * 2)
        fig.savefig('Figure_D_to_H_reference_scale.png', dpi=LOGICAL_DPI)
        plt.close(fig)
    report['warnings'] = sorted(set(str(w.message) for w in caught))
    (ROOT / 'figure_manifest.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({'figure': 'Figure_D_to_H', 'version': 2, 'warnings': report['warnings'],
                      'canvas': report['canvas_grid'], 'size_mm': report['size_mm']}, ensure_ascii=False, indent=2))
    return fig


if __name__ == '__main__':
    main()
