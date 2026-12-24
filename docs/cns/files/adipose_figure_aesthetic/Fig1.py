"""Reference-inspired five-panel figure; all quantitative inputs are illustrative.

Run in this directory with: python Fig1.py
Matplotlib text remains live in the SVG and embedded in the PDF.
"""
from pathlib import Path
import csv
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import numpy as np

BASE = Path(__file__).resolve().parent
STYLE = json.loads((BASE / 'style.json').read_text(encoding='utf-8'))
PALETTE = STYLE['palette']


def configure_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': [STYLE['font_family'], 'Helvetica', 'DejaVu Sans'],
        'font.size': STYLE['font_size'],
        'axes.linewidth': STYLE['line_width'],
        'axes.labelsize': 11.5,
        'xtick.labelsize': 10.5,
        'ytick.labelsize': 11.0,
        'xtick.major.size': 3.5,
        'ytick.major.size': 3.5,
        'xtick.major.width': 0.8,
        'ytick.major.width': 0.8,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'savefig.facecolor': 'white',
        'axes.facecolor': 'white',
        'figure.facecolor': 'white',
        'text.color': '#171717',
        'axes.edgecolor': '#333333',
        'axes.labelcolor': '#171717',
        'xtick.color': '#333333',
        'ytick.color': '#333333',
        'legend.frameon': False,
        'mathtext.default': 'regular',
    })


def section_title(ax, y, text):
    """A group divider interrupted by its centered, white-backed title."""
    ax.axhline(y, color='#3c3c3c', lw=0.85, zorder=1)
    ax.text(.5, y, f'  {text}  ', transform=ax.get_yaxis_transform(),
            va='center', ha='center', fontsize=11.5,
            bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 2},
            clip_on=False, zorder=8)


def proportion_axis(fig, rect, ylabel):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 82)
    ax.set_ylim(12, 0)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_xlabel('proportion (%)', labelpad=0.5)
    ax.set_ylabel(ylabel, labelpad=5)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(.8)
    ax.tick_params(axis='y', pad=1.5)
    return ax


def plot_bar_samples(ax, rows, rng, outlier=None):
    """Illustrative group means, sample dots, and sample SEM; no hypothesis test."""
    records = []
    for group, subgroup, y, center, spread, n, color in rows:
        vals = np.clip(rng.normal(center, spread, n), .5, 80)
        if outlier and (group, subgroup) in outlier:
            vals[-1] = outlier[(group, subgroup)]
        avg = float(np.mean(vals))
        sem = float(np.std(vals, ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        ax.barh(y, avg, height=.62, color=color, edgecolor='#3e3e3e',
                linewidth=.7, zorder=2)
        ax.errorbar(avg, y, xerr=sem, fmt='none', color='#333333',
                    elinewidth=.8, capsize=2.5, capthick=.8, zorder=3)
        jitter = rng.uniform(-.18, .18, n)
        ax.scatter(vals, y+jitter, s=10.5, facecolor=color,
                   edgecolor='#333333', lw=.65, zorder=4)
        for replicate, value in enumerate(vals, 1):
            records.append({'cell_type': group, 'subgroup': subgroup,
                            'replicate': replicate, 'proportion_percent': float(value),
                            'mean_percent': avg, 'sem_percent': sem})
    return records


def draw_panel_c(fig):
    ax = proportion_axis(fig, [.543, .320, .188, .270], 'methods')
    rows = [
        ('adipocytes', 'snSeq', 1.25, 21, 9, 7, '#9b7ba1'),
        ('immune', 'scSeq', 3.90, 26, 11, 7, '#94b9cd'),
        ('immune', 'snSeq', 5.05, 22, 11, 7, '#d6e6f2'),
        ('vascular', 'scSeq', 7.10, 9, 4, 7, '#3e9969'),
        ('vascular', 'snSeq', 8.25, 20, 10, 7, '#9bdfb3'),
        ('FAPs', 'scSeq', 10.25, 45, 11, 7, '#ed8c2f'),
        ('FAPs', 'snSeq', 11.40, 35, 14, 7, '#f2bd45'),
    ]
    data = plot_bar_samples(ax, rows, np.random.default_rng(43),
                            {('immune', 'snSeq'): 56,
                             ('vascular', 'snSeq'): 47,
                             ('FAPs', 'snSeq'): 79})
    ax.set_yticks([r[2] for r in rows], [r[1] for r in rows])
    for y, label in [(0, 'adipocytes'), (2.75, 'immune'),
                     (6.00, 'vascular'), (9.10, 'FAPs')]:
        section_title(ax, y, label)
    return [ax], data


def draw_panel_d(fig):
    ax = proportion_axis(fig, [.805, .320, .187, .271], 'WAT depots')
    rows = [
        ('adipocytes', 'sc', .8, 15, 10, 7, '#ead2ed'),
        ('adipocytes', 'om', 1.55, 25, 12, 4, '#c7b1cc'),
        ('adipocytes', 'pv', 2.30, 35, 0, 1, '#9b7ba1'),
        ('immune', 'sc', 4.00, 25, 16, 9, '#d6e6f2'),
        ('immune', 'om', 4.75, 21, 4, 6, '#b4cfe1'),
        ('immune', 'pv', 5.50, 13, 0, 1, '#94b9cd'),
        ('vascular', 'sc', 7.20, 16, 8, 9, '#c4f4d0'),
        ('vascular', 'om', 7.95, 8, 3, 5, '#68b68d'),
        ('vascular', 'pv', 8.70, 18, 0, 1, '#3e9969'),
        ('FAPs', 'sc', 10.30, 37, 17, 9, '#f4e65c'),
        ('FAPs', 'om', 11.05, 50, 8, 5, '#eda935'),
        ('FAPs', 'pv', 11.80, 34, 0, 1, '#ed8c2f'),
    ]
    data = plot_bar_samples(ax, rows, np.random.default_rng(45),
                            {('immune', 'sc'): 56, ('vascular', 'sc'): 48,
                             ('FAPs', 'sc'): 80})
    ax.set_ylim(12.2, 0)
    ax.set_yticks([r[2] for r in rows], [r[1] for r in rows])
    for y, label in [(0, 'adipocytes'), (3.05, 'immune'),
                     (6.40, 'vascular'), (9.50, 'FAPs')]:
        section_title(ax, y, label)
    return [ax], data


RADAR_DATA = {
    'method': {
        'kBET': {'limit': .5, 'ticks': [.25, .5],
                 'raw': [.20,.30,.04,.09,.01],
                 'Harmony': [.12,.27,.05,.04,.01],
                 'scVI': [.23,.23,.40,.22,.06],
                 'BBKNN': [.14,.14,.11,.16,.01],
                 'rPCA': [.08,.15,.04,.41,.06]},
        'ARI': {'limit': .12, 'ticks': [.06,.12],
                'raw': [.064,.070,.085,.080,.020],
                'Harmony': [.102,.096,.060,.068,.002],
                'scVI': [.065,.063,.028,.027,.008],
                'BBKNN': [.056,.077,.084,.077,.014],
                'rPCA': [.037,.038,.018,.014,.009]},
    },
    'depot': {
        'kBET': {'limit': .5, 'ticks': [.25,.5],
                 'raw': [.16,.11,.25,.08,.02],
                 'Harmony': [.09,.29,.14,.03,.00],
                 'scVI': [.28,.12,.40,.17,.18],
                 'BBKNN': [.12,.04,.05,.02,.06],
                 'rPCA': [.06,.18,.02,.04,.05]},
        'ARI': {'limit': .2, 'ticks': [.1,.2],
                'raw': [.038,.055,.061,.066,.154],
                'Harmony': [.042,.046,.033,.041,.060],
                'scVI': [.052,.064,.040,.041,.080],
                'BBKNN': [.060,.070,.077,.077,.065],
                'rPCA': [.017,.035,.017,.020,.025]},
    },
    'cohort': {
        'kBET': {'limit': .1, 'ticks': [.05,.1],
                 'raw': [.00,.025,.020,.025,.012],
                 'Harmony': [.00,.040,.030,.055,.014],
                 'scVI': [.00,.070,.050,.020,.030],
                 'BBKNN': [.00,.018,.008,.007,.00],
                 'rPCA': [.00,.018,.015,.021,.020]},
        'ARI': {'limit': .6, 'ticks': [.3,.6],
                'raw': [.37,.41,.43,.44,.37],
                'Harmony': [.07,.14,.11,.13,.14],
                'scVI': [.13,.19,.13,.13,.20],
                'BBKNN': [.48,.52,.35,.35,.32],
                'rPCA': [.06,.13,.06,.04,.05]},
    },
}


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


def write_csv(path, rows):
    if not rows:
        return
    with path.open('w', newline='', encoding='utf-8-sig') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def build_figure():
    """Return a live Matplotlib Figure for re-rendering and editing tools."""
    from panel_a import draw_panel_a
    from panel_b import draw_panel_b
    configure_style()
    fig = plt.figure(figsize=(STYLE['figure_width_inches'], STYLE['figure_height_inches']))
    axes_a, data_a = draw_panel_a(fig, PALETTE)
    axes_b, data_b = draw_panel_b(fig, PALETTE)
    axes_c, data_c = draw_panel_c(fig)
    axes_d, data_d = draw_panel_d(fig)
    axes_e, data_e = draw_panel_e(fig)
    for label,x,y in [('a',.012,.998),('b',.012,.623),('c',.482,.623),
                      ('d',.766,.623),('e',.012,.271)]:
        fig.text(x,y,label,fontsize=23.5,ha='left',va='top',fontweight='normal')
    fig.text(.008,.0012,'Aesthetic reconstruction | illustrative data',
             fontsize=5.8,color='#777777',ha='left',va='bottom')
    # The source uses relatively generous lettering within a dense grid.
    for text in fig.findobj(Text):
        text.set_fontsize(text.get_fontsize() * STYLE['typography_scale'])
    data = {'metadata': data_a, 'network': data_b, 'methods': data_c,
            'depots': data_d, 'radar': data_e,
            'provenance': 'All numerical values are illustrative; no biological conclusion or statistical significance is claimed.'}
    return fig, data


def main():
    fig, data = build_figure()
    data_dir = BASE / 'source_data'
    data_dir.mkdir(exist_ok=True)
    (data_dir/'demo_data.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    write_csv(data_dir/'methods_demo.csv',data['methods'])
    write_csv(data_dir/'depots_demo.csv',data['depots'])
    write_csv(data_dir/'metadata_demo.csv',data['metadata']['studies'])
    write_csv(data_dir/'network_nodes_demo.csv',data['network']['nodes'])
    write_csv(data_dir/'network_edges_demo.csv',
              [{'source':a,'target':b} for a,b in data['network']['edges']])
    radar_rows = []
    categories = ['all','FAPs','vascular','immune','adipocytes']
    for group,metrics in data['radar'].items():
        for metric,values in metrics.items():
            for method in ['raw','Harmony','scVI','BBKNN','rPCA']:
                radar_rows.extend({'batch_factor':group,'metric':metric,'method':method,
                                   'category':cat,'value':value}
                                  for cat,value in zip(categories,values[method]))
    write_csv(data_dir/'radar_demo.csv',radar_rows)
    # Fixed output names support Tavotto and reproducible replacement.
    fig.savefig('Fig1.pdf', metadata={'Title':'Aesthetic reconstruction with illustrative data',
                                    'Subject':'Five-panel visual style reconstruction; no empirical claim.'})
    fig.savefig('Fig1.svg')
    fig.savefig('Fig1.png', dpi=STYLE['export_dpi'])
    fig.savefig('Fig1.tiff', dpi=STYLE['export_dpi'], pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig('Fig1_preview.png', dpi=STYLE['preview_dpi'])
    plt.close(fig)
    print('Exported Fig1.pdf, Fig1.svg, Fig1.png, Fig1.tiff, and Fig1_preview.png')


if __name__ == '__main__':
    main()
