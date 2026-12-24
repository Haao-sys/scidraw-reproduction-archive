"""Panel e · 整合方法的 kBET 与 ARI
队列和网络使用演示数值。 仅供版式参考。
修改位置见 RADAR_DATA 中的分层方式、方法与五个维度。使用包内示例。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_e.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from Fig1 import (Line2D, PALETTE, RADAR_DATA, Rectangle, STYLE, Text, configure_style, np)


# Fig1.py · L193–259
def draw_panel_e(fig):
    axes = []
    theta = np.linspace(0, 2*np.pi, 5, endpoint=False)
    theta_close = np.r_[theta, theta[0]]
    for group_i, (group, metrics) in enumerate(RADAR_DATA.items()):
        x0 = [0.001,.335,.673][group_i]
        width = [.326,.326,.326][group_i]
        fig.add_artist(Rectangle((x0,.065), width,.182,
                                  transform=fig.transFigure, fill=False,
                                  ec='#333333', lw=.85, zorder=0))
        fig.text(x0+width/2,.247, f'  {group}  ', ha='center', va='center',
                 fontsize=11.5, bbox={'fc':'white','ec':'none','pad':2})
        for j, (metric, values) in enumerate(metrics.items()):
            # Match width/height in inches so all six radar axes are circles.
            polar_x = x0 + .012 + j*.160
            ax = fig.add_axes([polar_x,.119,.145,.1106], projection='polar')
            axes.append(ax)
            ax.set_theta_zero_location('N')
            ax.set_theta_direction(-1)
            ax.set_ylim(0, values['limit'])
            ax.set_xticks(theta, [])
            ax.set_yticks(values['ticks'])
            ax.set_yticklabels([f'{v:g}' for v in values['ticks']], fontsize=10)
            for tick in ax.get_yticklabels():
                tick.set_horizontalalignment('right')
            ax.set_rlabel_position(0)
            ax.tick_params(pad=0)
            ax.set_facecolor('#f8f8f8')
            ax.spines['polar'].set_visible(False)
            ax.xaxis.grid(True, color='#d4d4d4', lw=.65)
            ax.yaxis.grid(False)
            # A muted blue intermediate circle mirrors the visual reference.
            angles = np.linspace(0,2*np.pi,180)
            ax.plot(angles, np.full_like(angles,values['limit']),
                    color='#cccccc', ls=(0,(4,3)), lw=.65, zorder=1, clip_on=False)
            ax.plot(angles, np.full_like(angles,values['limit']*.5),
                    color='#77adb7', ls='--', lw=.75, zorder=1)
            for name in ['raw','Harmony','scVI','BBKNN','rPCA']:
                radial = np.r_[values[name],values[name][0]]
                ax.plot(theta_close, radial, color=PALETTE[name],
                        lw=1.25, marker='o', ms=4.6, mfc=PALETTE[name],
                        mec=PALETTE[name], mew=.3, alpha=.98, zorder=3)
            ax.text(0, 0, '0', fontsize=9.5, ha='right', va='bottom', zorder=9)
            fig.text(polar_x+.0725, .105, metric, ha='center', va='top', fontsize=11.5)
            if metric == 'kBET':
                fig.text(polar_x+.0725,.087,'(acceptance rate)',ha='center',va='top',fontsize=11)

    handles = [Line2D([0],[0], color=PALETTE[name], marker='o', lw=1.25, ms=6,
                      label=name) for name in ['raw','Harmony','scVI','BBKNN','rPCA']]
    fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(.088,.012),
               ncol=5, handlelength=1.7, handletextpad=.4, columnspacing=2.2,
               fontsize=11.5, borderaxespad=0)
    # A five-spoke orientation key, placed separately from the shared legend.
    key = fig.add_axes([.804,.002,.073,.042])
    key.set_xlim(-1.45,1.45); key.set_ylim(-1.4,1.6); key.axis('off')
    directions = [(0,1.1), (1.046,.340),(.647,-.890),(-.647,-.890),(-1.046,.340)]
    for px,py in directions:
        key.annotate('', xy=(px,py),xytext=(0,0),
                      arrowprops={'arrowstyle':'->','lw':.8,'color':'#171717',
                                  'shrinkA':0,'shrinkB':0})
    fig.text(.840,.052,'all',ha='center',va='center',fontsize=10)
    fig.text(.794,.034,'adipocytes',ha='right',va='center',fontsize=10)
    fig.text(.881,.034,'FAPs',ha='left',va='center',fontsize=10)
    fig.text(.818,.007,'immune',ha='right',va='center',fontsize=10)
    fig.text(.861,.007,'vascular',ha='left',va='center',fontsize=10)
    axes.append(key)
    return axes, RADAR_DATA

def build_panel():
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    draw_panel_e(fig)
    (label, x, y) = ('e', 0.012, 0.271)
    fig.text(x, y, label, fontsize=23.5, ha='left', va='top', fontweight='normal')
    for text in fig.findobj(Text):
        text.set_fontsize(text.get_fontsize() * STYLE['typography_scale'])
    return fig

def export(dpi=360, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
    box = 'tight'
    for ext in formats:
        fig.savefig(out / f"panel_e.{ext}", dpi=dpi, bbox_inches=box,
                    pad_inches=0.09, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
