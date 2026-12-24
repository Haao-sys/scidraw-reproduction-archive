"""Panel C · IgG 与 ZBTB10 信号
定量值和统计标签为演示内容。J 使用参考图中的条带。 仅供版式参考。
修改位置见 heatmap_data() 的两组 TSS 信号。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_C.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panel_discovery import (BASE, LinearSegmentedColormap, PT, axes, heatmap_data, np)
from Fig1 import (HEIGHT_MM, WIDTH_MM, panel, style)


# panel_discovery.py · L186–215
def draw_heatmaps(fig):
    # The source red-yellow-light-cyan-blue map is retained to match the supplied
    # visual language; this is a reconstruction rather than a palette redesign.
    cmap=LinearSegmentedColormap.from_list('reference_heatmap',
       [(0,'#BC0028'),(.16,'#E92E2E'),(.34,'#FA7046'),(.53,'#F6DB80'),
        (.64,'#FCF8B8'),(.75,'#7DC5DC'),(.88,'#528FC5'),(1,'#343996')],N=256)
    igg,zbtb=heatmap_data()
    (BASE/'data').mkdir(exist_ok=True)
    np.savez_compressed(BASE/'data'/'heatmaps_demo.npz',IgG=igg,ZBTB10=zbtb,
                        gene_distance_kb=np.linspace(-3,3,igg.shape[1]))
    specs=[('IgG',38,126,171,2.,igg),('ZBTB10',234,134,375,14.,zbtb)]
    for label,left,width,cbarleft,vmax,values in specs:
        ax=axes(fig,left,545,width,725,'C_heatmap_'+label)
        im=ax.imshow(values,cmap=cmap,vmin=0,vmax=vmax,interpolation='nearest',
                     aspect='auto',extent=[-3,3,0,len(values)],rasterized=True)
        ax.set_xticks([-3,0,3])
        ax.set_xticklabels(['-3.0','TSS','3.0Kb'],fontsize=18*PT)
        ax.tick_params(axis='x',length=0,pad=2)
        ax.set_yticks([])
        ax.spines[['top','right','left','bottom']].set_visible(True)
        for s in ax.spines.values():s.set_linewidth(.45)
        ax.set_xlabel('Gene distance (bp)',fontsize=18*PT,labelpad=1)
        ax.set_title(label,fontsize=20*PT,pad=3)
        cax=axes(fig,cbarleft,545,12,725,'C_colorbar_'+label)
        ticks=np.arange(0,2.01,.25) if label=='IgG' else np.arange(0,14,2)
        cb=fig.colorbar(im,cax=cax,ticks=ticks)
        cb.ax.tick_params(labelsize=17*PT,length=0,pad=2)
        cb.outline.set_linewidth(.4)
        if label=='IgG':cb.ax.set_yticklabels([f'{v:.2f}' for v in ticks])
    return igg,zbtb

def build_panel():
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    draw_heatmaps(fig)
    (letter, x, y) = ('C', 5, 483)
    panel(fig, letter, x, y)
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_C.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.045, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
