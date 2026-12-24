"""Panel k: editable geometric reconstruction of the reference gene network.

Node locations and approximate colours are visually estimated from the supplied
image. Edges are illustrative category memberships, not recovered biological data.
All circles, lines and labels are vector artists; the reference is never pasted.
"""
from pathlib import Path
import csv
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from layout import BASE, W, H, PT, axes, text

# The coordinate system is the 881 x 794 pixel enlarged crop of the original.
# Its top-left is (827, 966) in the shared 1408-pixel layout.
SCALE = 2134 / 1408
CROP_X, CROP_Y = 827., 966.
SOURCE_CROP_X, SOURCE_CROP_Y = int(CROP_X*SCALE), int(CROP_Y*SCALE)

CATEGORIES = {
    'p53': ('Signal transduction by p53-class mediator', '#1f78b4'),
    'chromatin': ('Chromatin remodelling', '#28a32c'),
    'histone': ('Histone modification', '#9467bd'),
    'death': ('Programmed cell death', '#d974c0'),
    'cycle': ('Cell-cycle regulation', '#b8bd21'),
    'dna': ('DNA damage response', '#22b8c9'),
}

HUBS = {
    'p53': (286, 539, 37, 'Signal transduction by\np53-class mediator'),
    'chromatin': (407, 614, 32, 'Chromatin remodelling'),
    'histone': (514, 553, 36, 'Histone\nmodification'),
    'death': (581, 528, 39, 'Programmed cell\ndeath'),
    'cycle': (456, 509, 40, 'Cell-cycle\nregulation'),
    'dna': (551, 336, 41, 'DNA damage response'),
}

# name, source-crop x/y, principal category, optional extra memberships.
# Locations follow individual nodes, including the uneven spacing and long fan
# above the DNA hub. These are aesthetic reconstruction coordinates only.
NODE_SPEC = [
 ('Ascc3',371,171,'dna',''),('Smc1',398,162,'dna',''),('Gigyf2',421,169,'dna',''),
 ('Fmr1',451,148,'dna',''),('Uba6',469,177,'dna',''),('Tlk2',479,156,'dna',''),
 ('Polq',516,149,'dna',''),('Fxr1',547,160,'dna',''),('Ccnd1',580,154,'dna','cycle'),
 ('Setd2',566,176,'dna','histone'),('Rps6ka6',621,167,'dna',''),('Ppp4r2',650,156,'dna',''),
 ('Usp7',624,192,'dna',''),('Baz1b',654,181,'dna',''),('Dhx9',685,197,'dna',''),
 ('Rbbp6',658,222,'dna','p53'),('Ube2d3',712,221,'dna',''),('Rad23b',758,242,'dna',''),
 ('Prkdc',683,266,'dna',''),('Smarce1',747,274,'dna','chromatin'),('Psmd14',782,270,'dna',''),
 ('Usp47',770,304,'dna',''),('Hspa5',724,325,'dna','death'),('Apaf1',698,331,'death',''),
 ('Shprh',806,357,'dna',''),('Hspb1',763,409,'dna','death'),('Rasa1',796,401,'cycle','death'),
 ('Tle1',803,425,'death',''),('Epc2',786,437,'histone','death'),('Pdia3',838,468,'death',''),
 ('Hdgf',821,487,'dna',''),('Fbxw7',756,497,'dna','cycle'),('Kras',815,526,'dna',''),
 ('Fn1',809,554,'death',''),('Lmnb1',747,573,'cycle',''),('Ywhaz',703,590,'death',''),
 ('Tomm20',697,633,'histone','death'),('Eif4e',680,650,'dna',''),('Trim37',720,713,'histone',''),
 ('Bard1',690,739,'cycle','dna'),('Trpm7',657,734,'death',''),('Hsp90aa1',650,769,'cycle',''),
 ('Taf2',616,750,'dna',''),('Kpna1',610,733,'histone',''),('Caap1',598,759,'death',''),
 ('Hif1a',558,767,'death',''),('Smad4',514,772,'cycle','death'),('Dek',499,755,'cycle','histone'),
 ('Hspd1',483,738,'chromatin','death'),('Ddx8',447,762,'chromatin',''),('Morc2a',415,739,'histone',''),
 ('Pkm',398,751,'dna',''),('Bub1',349,749,'cycle',''),('Rock2',352,719,'cycle',''),
 ('Ncapg',307,735,'dna','cycle'),('Aen',293,708,'p53',''),('Npat',263,704,'cycle',''),
 ('Sox2',249,676,'dna',''),('Mier1',267,665,'cycle',''),('Zmat3',196,640,'p53',''),
 ('Zzz3',255,638,'dna','chromatin'),('Chd4',296,646,'chromatin',''),('Rb1',345,688,'chromatin','cycle'),
 ('Naa16',369,651,'dna',''),('Rps6',434,686,'cycle',''),('Cul3',490,671,'cycle',''),
 ('Tcp1',521,715,'dna',''),('Chtop',554,680,'dna','histone'),('Cdk4',592,694,'cycle',''),
 ('Scrap',621,712,'p53',''),('Anp32b',662,704,'chromatin',''),('Mbip',651,680,'histone',''),
 ('Top2b',638,638,'cycle','dna'),('Kif20b',658,606,'p53',''),('Anapc1',567,649,'cycle',''),
 ('Picalm',507,646,'cycle','death'),('Smarca5',533,625,'histone','chromatin'),
 ('Calm1',529,600,'chromatin',''),('Ppp2ca',586,609,'cycle','death'),('Mki67',688,571,'cycle',''),
 ('Cdca73',662,539,'cycle',''),('Usp1',743,545,'dna',''),('Morf4l2',729,524,'histone',''),
 ('Parg',700,504,'cycle','dna'),('Sup16',647,467,'dna',''),('Hspa8',681,453,'cycle','death'),
 ('Hmgn1',720,456,'chromatin','death'),('Ppp4r3a',730,445,'cycle',''),('Mapk8',710,432,'histone','death'),
 ('Ercc5',672,421,'dna',''),('Ctnnb1',613,424,'p53','death'),('Pcna',682,397,'dna','cycle'),
 ('Smarcad1',651,382,'chromatin','dna'),('Rps6kb1',636,400,'dna',''),('Pkp4',560,383,'dna',''),
 ('Ranbp1',562,440,'cycle',''),('Rdx',580,479,'dna',''),('Ptges3',524,423,'dna',''),
 ('Ivns1abp',517,394,'death','dna'),('Rictor',476,445,'chromatin',''),('G2e3',451,538,'cycle',''),
 ('Pds5b',449,565,'dna','cycle'),('Rev1',380,559,'dna',''),('Pold3',455,625,'chromatin','histone'),
 ('Atad5',408,633,'chromatin','dna'),('Kdm1a',289,619,'chromatin','histone'),
 ('Cc nl1',267,598,'dna',''),('Yme1l1',325,575,'cycle','death'),('Zfp451',265,572,'chromatin',''),
 ('Chd1',208,558,'dna','chromatin'),('Rock1',176,565,'dna',''),('Ythdc2',213,510,'dna',''),
 ('Dyrk1a',165,478,'dna','p53'),('Jarid2',220,468,'chromatin',''),('Ep300',184,424,'dna','histone'),
 ('Pkn2',204,411,'dna',''),('Prpf40a',282,489,'cycle',''),('Ncl',319,523,'chromatin',''),
 ('Ythdf2',336,503,'dna',''),('Blm',413,499,'dna','cycle'),('Mif',415,479,'cycle',''),
 ('Hnrnpk',325,480,'dna',''),('Naa15',349,460,'dna',''),('Kat6a',388,447,'histone',''),
 ('Hdac2',418,459,'histone',''),('Serbp1',351,420,'cycle',''),('Baz1a',329,407,'cycle',''),
 ('Prkacb',283,434,'dna',''),('Ppp4r3b',280,449,'cycle',''),('Kdm6a',275,412,'death','chromatin'),
 ('Ncoa6',267,390,'chromatin',''),('Gnai2',280,374,'cycle',''),('Tnks2',236,349,'dna',''),
 ('Zfp207',298,336,'cycle',''),('Dbf4',315,350,'dna','cycle'),('Csnk2a2',336,319,'dna',''),
 ('Rps6ka3',363,369,'dna',''),('Rbbp7',433,375,'cycle','chromatin'),('Ybx1',421,335,'chromatin',''),
 ('Rttn',441,340,'dna',''),('Fzd3',495,339,'cycle',''),('Cltc',450,315,'cycle',''),
 ('Dnmt1',434,281,'death','chromatin'),('Htt',465,268,'dna',''),('Trrap',496,308,'dna',''),
 ('Emsy',307,268,'dna','chromatin'),('Polk',307,289,'dna',''),('Rad21',347,223,'dna',''),
 ('Slf2',334,200,'dna',''),('Ptorf',544,256,'dna',''),('Zwint',581,272,'dna',''),
 ('Cyp110',642,294,'cycle','dna'),
]

LABEL_REPLACEMENTS = {'Cc nl1':'Ccnl1', 'Cdca73':'Cdc73', 'Sup16':'Supt16',
                      'Scrap':'Srcap','Ptorf':'Ptrf','Cyp110':'Ccp110'}


def _estimate_colours():
    """Colour-only measurements near each manually located visible node.

    Text and low-saturation line/white pixels are excluded. This records a colour
    approximation rather than inferring gene-level quantitative measurements.
    """
    reference = np.asarray(Image.open(BASE/'source_data/reference.png').convert('RGB'))/255.
    cmap=plt.get_cmap('jet')
    scale_values=np.linspace(.52,1.72,512)
    scale_rgb=cmap(np.linspace(0,1,512))[:,:3]
    out=[]
    for idx,(name,x,y,cat,extras) in enumerate(NODE_SPEC):
        px,py=SOURCE_CROP_X+x,SOURCE_CROP_Y+y
        patch=reference[py-4:py+5,px-4:px+5].reshape(-1,3)
        sat=patch.max(1)-patch.min(1)
        valid=(sat>.5)&(patch.max(1)>.65)
        if np.any(valid):
            pixels=patch[valid]
            # Find the most frequent saturated RGB, suppressing antialiasing.
            bins=(pixels*15).round().astype(int)
            unique,counts=np.unique(bins,axis=0,return_counts=True)
            rgb=unique[counts.argmax()]/15.
            fc=float(scale_values[np.linalg.norm(scale_rgb-rgb,axis=1).argmin()])
        else:
            # A modest deterministic fallback only for obscured centres.
            fc=float([.90,1.04,1.14,.83,1.32][idx%5])
        out.append((LABEL_REPLACEMENTS.get(name,name),float(x),float(y),cat,extras,fc))
    return out


def _write_source_data(nodes):
    folder=BASE/'source_data'
    with (folder/'network_nodes_visual_estimates.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f);w.writerow(['gene_label','crop_x_px','crop_y_px','principal_category','extra_illustrative_categories','colour_matched_scale_value','source_status'])
        for row in nodes: w.writerow([*row,'Visual position/colour estimate; not experimental measurements'])
    edges=[]
    for name,x,y,cat,extra,fc in nodes:
        for group in [cat]+([extra] if extra else []):
            edges.append((name,group,'Illustrative category edge; not a recovered biological interaction'))
    with (folder/'network_edges_illustrative.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f);w.writerow(['gene_label','category_hub','source_status']);w.writerows(edges)
    return edges


def draw_network(fig):
    nodes=_estimate_colours()
    _write_source_data(nodes)
    # One fixed geometric canvas preserves the reference's irregular network.
    ax=axes(fig,CROP_X,CROP_Y,881/SCALE,794/SCALE,'gene_network',off=True)
    ax.set(xlim=(0,881),ylim=(794,0),aspect='equal')
    for name,x,y,cat,extra,fc in nodes:
        for group in [cat]+([extra] if extra else []):
            hx,hy,_,_=HUBS[group]
            ax.plot([x,hx],[y,hy],color=CATEGORIES[group][1],lw=1.55*PT/SCALE*3,
                    alpha=.58,solid_capstyle='round',zorder=1)
    norm=Normalize(.52,1.72)
    cmap=plt.get_cmap('jet')
    for name,x,y,cat,extra,fc in nodes:
        ax.add_patch(Circle((x,y),8.0,facecolor=cmap(norm(fc)),edgecolor='none',zorder=3))
        ax.text(x,y,name,fontsize=8.8*PT,color='black',ha='center',va='center',zorder=6)
    # Neutral hubs mask line convergence and carry the six category names.
    for group,(x,y,r,label) in HUBS.items():
        ax.add_patch(Circle((x,y),r,facecolor='#d0d0d0',edgecolor='none',zorder=4))
        if group=='dna':
            ax.text(x-12,y-7,'Cdk13',fontsize=10*PT,ha='center',va='center',zorder=7)
            ax.text(x,y+16,label,fontsize=10.4*PT,fontweight='bold',ha='center',va='center',zorder=7)
        else:
            ax.text(x,y,label,fontsize=10.1*PT,fontweight='bold',ha='center',va='center',zorder=7,linespacing=.95)
    # The G2e3 label is visible below the cell-cycle hub in the reference.
    ax.text(451,538,'G2e3',fontsize=9*PT,ha='center',va='center',zorder=7)
    text(fig,936,984,'Gene category',size=13)
    for row,(key,(label,col)) in enumerate(CATEGORIES.items()):
        x,y=843,1004+16*row
        fig.add_artist(Rectangle((x/W,1-(y+6)/H),41/W,12/H,
                                transform=fig.transFigure,facecolor=col,edgecolor='none'))
        text(fig,889,y,label,size=13)
    # Separate narrow colour key, faithfully aligned to the left of the network.
    cax=axes(fig,878,1160,17,321,'network_colour_key')
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_ticks([.6,.8,1.0,1.2,1.4,1.6])
    cb.ax.yaxis.set_ticks_position('left')
    cb.ax.yaxis.set_label_position('left')
    cb.set_label('Fold change (non-gene 1)',fontsize=13*PT,labelpad=6*PT)
    cb.ax.tick_params(labelsize=13*PT,width=.4,length=3*PT,pad=3*PT)
    cb.outline.set_linewidth(.6)
    return ax


if __name__=='__main__':
    from layout import style, WIDTH_MM, HEIGHT_MM
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_network(fig)
    fig.savefig(BASE/'qa/network_preview.png',dpi=196)
    fig.savefig(BASE/'qa/network_preview.pdf')
    plt.close(fig)
