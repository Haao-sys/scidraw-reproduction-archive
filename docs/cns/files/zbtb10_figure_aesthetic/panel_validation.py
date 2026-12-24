"""Panels F–H: source-matched validation charts with demonstration replicates.

The p-value strings are reference display annotations. They are neither calculated
from the demonstration data nor evidence of an experimental significance test.
"""
import csv
import numpy as np
from matplotlib.lines import Line2D
from layout import (BASE, PT, W, H, TEAL, PURPLE, MINT, LAVENDER,
                    ORANGE, axes, text, legend, simple_axis)


REPLICATES = [
    ('F', '786-O', 'IgG', [0.005, 0.007, 0.004]),
    ('F', '786-O', 'IP', [0.528, 0.535, 0.529]),
    ('F', 'OS-RC-2', 'IgG', [0.004, 0.006, 0.004]),
    ('F', 'OS-RC-2', 'IP', [0.613, 0.641, 0.637]),
    ('G', 'reporter', 'Vector', [0.979, 1.009, 1.003]),
    ('G', 'reporter', 'OE-ZBTB10', [0.296, 0.329, 0.315]),
    ('H', 'reporter', 'NC', [0.987, 1.014, 0.998]),
    ('H', 'reporter', 'si#1', [3.84, 4.25, 3.93]),
    ('H', 'reporter', 'si#2', [3.94, 4.11, 3.94]),
]


def _save_demo_data():
    target = BASE/'data'/'validation_demo.csv'
    target.parent.mkdir(exist_ok=True)
    with target.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['panel', 'sample', 'group', 'replicate', 'value', 'data_status'])
        for panel, sample, group, values in REPLICATES:
            for i, value in enumerate(values, start=1):
                writer.writerow([panel, sample, group, i, value, 'synthetic demonstration'])


def _bar_points(ax, x, values, fill, point, width=44, spread=14, marker_px=16):
    values = np.asarray(values, dtype=float)
    mean = values.mean()
    sem = values.std(ddof=1)/np.sqrt(values.size)
    ax.bar(x, mean, width=width, facecolor=fill, edgecolor='#111111',
           linewidth=.65, zorder=1)
    ax.errorbar([x], [mean], yerr=[sem], fmt='none', ecolor='#111111',
                capsize=4.8*PT, elinewidth=.55, capthick=.55, zorder=4)
    ax.scatter(x+np.linspace(-spread, spread, values.size), values,
               s=(marker_px*PT)**2, facecolors=point, edgecolors='#111111',
               linewidths=.65, zorder=3, clip_on=False)


def _bracket(ax, left, right, top, left_end, right_end, label, label_y,
             fontsize=23):
    ax.plot([left,left,right,right], [left_end,top,top,right_end],
            color='#111111', linewidth=.65, solid_capstyle='butt', clip_on=False)
    ax.text((left+right)/2, label_y, label, fontsize=fontsize*PT,
            ha='center', va='center', color='#111111')


def _marker_legend(fig, x, y, label, color, size=18):
    fig.add_artist(Line2D([x/W], [1-y/H], transform=fig.transFigure,
                         marker='o', markersize=13*PT,
                         markeredgewidth=.65, markeredgecolor='#111111',
                         markerfacecolor=color, linestyle='none'))
    text(fig, x+13, y, label, size=size)


def draw_validation(fig):
    """Draw the three validation panels on their fixed reference rectangles."""
    _save_demo_data()

    # F — qPCR-like enrichment; each source group uses three visible replicates.
    ax = axes(fig, 514, 1008, 335, 338, name='F_validation')
    simple_axis(ax)
    ax.set_xlim(0, 335)
    ax.set_ylim(0, 1.2)
    ax.set_yticks(np.arange(0, 1.201, .2))
    ax.set_yticklabels([f'{n:.1f}' for n in np.arange(0, 1.201, .2)])
    ax.set_xticks([77, 256], ['786-O', 'OS-RC-2'])
    ax.tick_params(axis='x', pad=3)
    ax.set_ylabel('%Input', labelpad=6, fontweight='normal')
    for x, record, fill, point in [
        (43, REPLICATES[0], MINT, TEAL),
        (110, REPLICATES[1], LAVENDER, PURPLE),
        (222, REPLICATES[2], MINT, TEAL),
        (290, REPLICATES[3], LAVENDER, PURPLE),
    ]:
        _bar_points(ax, x, record[3], fill, point, width=44, spread=14)
    _bracket(ax, 43, 110, .785, .075, .61, '<0.001', .865)
    _bracket(ax, 222, 290, .785, .075, .715, '<0.001', .865)
    legend(fig, 548, 1019, [('IgG', TEAL), ('IP', PURPLE)], size=22, dy=27,
           marker_px=16)

    # G — matching slim plot with room above the bars for the long bracket.
    ax = axes(fig, 937, 1020, 167, 332, name='G_reporter')
    simple_axis(ax)
    ax.set_xlim(0,167)
    ax.set_ylim(0,1.5)
    ax.set_yticks([0,.5,1,1.5])
    ax.set_yticklabels(['0.0','0.5','1.0','1.5'])
    ax.set_xticks([45,117], ['', ''])
    ax.set_ylabel('Relative luciferase activity', fontweight='bold', labelpad=0)
    _bar_points(ax,45,REPLICATES[4][3],MINT,TEAL,width=44,spread=14)
    _bar_points(ax,117,REPLICATES[5][3],LAVENDER,PURPLE,width=44,spread=14)
    _bracket(ax,45,117,1.20,1.105,.405,'<0.0001',1.285,fontsize=23)
    legend(fig, 967, 1012, [('Vector',TEAL),('OE-ZBTB10',PURPLE)],
           size=22,dy=26,marker_px=16)

    # H — three perturbation groups; sparse top legend reproduces the source.
    ax = axes(fig, 1173, 1020, 200, 332, name='H_reporter')
    simple_axis(ax)
    ax.set_xlim(0,200)
    ax.set_ylim(0,8)
    ax.set_yticks([0,2,4,6,8])
    ax.set_xticks([39,99,160], ['', '', ''])
    ax.set_ylabel('Relative luciferase activity',fontweight='bold',labelpad=0)
    _bar_points(ax,39,REPLICATES[6][3],MINT,TEAL,width=39,spread=12,marker_px=13)
    _bar_points(ax,99,REPLICATES[7][3],LAVENDER,PURPLE,width=39,spread=12,marker_px=13)
    _bar_points(ax,160,REPLICATES[8][3],'#F7DDB4',ORANGE,width=39,spread=12,marker_px=13)
    _bracket(ax,39,99,5.05,1.35,4.45,'<0.0001',5.60,fontsize=22)
    _bracket(ax,39,160,6.55,6.05,4.45,'<0.0001',7.10,fontsize=22)
    _marker_legend(fig,1196,991,'NC',TEAL,size=18)
    _marker_legend(fig,1253,991,'si#2',ORANGE,size=18)
    _marker_legend(fig,1196,1023,'si#1',PURPLE,size=18)


if __name__ == '__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from layout import WIDTH_MM,HEIGHT_MM,style
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_validation(fig)
    fig.savefig(BASE/'validation_preview.png',dpi=W/(WIDTH_MM/25.4))
    plt.close(fig)
