"""Native editable reconstruction of the table and bar summaries in panel B.

Continuous positions are image estimates; sample points only recreate density.
"""
import json
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrow
from layout import BASE, W, H, PT, WT, HET, RED, axes, text, panel, swatch, style

DATA = json.loads((BASE/'source_data/panel_b_display.json').read_text(encoding='utf-8'))
TABLE_CMAP = LinearSegmentedColormap.from_list('reference_table',
    ['#65233E','#A33273','#C85E8C','#E2A6A0','#F9F4BA'])


def _figrect(fig, x, y, w, h, color, ec='#535353', lw=.45):
    p=Rectangle((x/W,1-(y+h)/H), w/W,h/H,transform=fig.transFigure,
                facecolor=color,edgecolor=ec,linewidth=lw)
    fig.add_artist(p)


def _styled_axis(fig, box, name, rows_y, top, bottom, lim):
    ax=axes(fig,box,name)
    ax.set_xlim(*lim);ax.set_ylim(bottom,top)
    ax.set_yticks(rows_y);ax.set_yticklabels([])
    ax.tick_params(axis='y',length=2.3,width=.5)
    ax.tick_params(axis='x',labelsize=19*PT)
    return ax


def _display_points(row, i, group):
    # Fixed offsets reproduce sample density and spread, not original samples.
    offsets = np.array([-1.35,-1.00,-.72,-.39,.05,.34,.72,1.32]) if group=='wt' else np.array([-.93,-.28,.36,1.02])
    offsets = np.roll(offsets, i % len(offsets))
    center, err = row[group],row[group+'_err']
    values = np.maximum(.00035,center + offsets*err*1.68)
    if i == 0 and group=='wt': values[-1] = .105
    if i == 0 and group=='het': values[-1] = .111
    if i == 2 and group=='het': values[-2:] = [.116,.121]
    if i == 5 and group=='wt': values[-1] = .109
    if i == 10 and group=='wt': values[-1] = .119
    return values


def draw_panel_b(fig):
    swatch(fig,572,11,WT,'WT',size=22,width=14)
    swatch(fig,572,32,HET,'Het',size=22,width=14)
    text(fig,640,24,'*',29,color=RED,fontweight='bold')
    text(fig,657,20,'p<0.05',21)
    fig.add_artist(Line2D([636/W,636/W],[1-9/H,1-32/H],transform=fig.transFigure,color='#555555',lw=.55))
    text(fig,788,39,'Nuclei',24,ha='center')
    text(fig,875,39,'Genes',24,ha='center')
    text(fig,1040,19,'All nuclei',24,ha='center')
    swatch(fig,980,42,WT,'WT',size=24,width=14)
    swatch(fig,1048,42,HET,'Het',size=24,width=14)
    text(fig,1285,19,'Normalized to WT',24,ha='center')
    swatch(fig,1267,42,HET,'Het',size=24,width=14)
    text(fig,1520,19,'89 unique DEGs',24,ha='center')
    text(fig,1450,44,'WT',24)
    text(fig,1546,44,'Het',24)
    for x,col in [(1443,'#111111'),(1538,HET)]:
        fig.add_artist(FancyArrow(x/W,1-53/H,0,18/H,width=2/W,head_width=11/W,
            head_length=12/H,length_includes_head=True,transform=fig.transFigure,color=col,lw=0))

    groups=[(0,12,58,314,'Excitatory\nneurons'),(12,21,326,518,'Inhibitory\nneurons')]
    exported=[]
    for start,end,y0,y1,label in groups:
        n=end-start
        ys=np.linspace(y0+(y1-y0)/n/2,y1-(y1-y0)/n/2,n)
        rowheight=(y1-y0)/n
        sidebar=FancyBboxPatch((539/W,1-y1/H),59/W,(y1-y0)/H,
             boxstyle='round,pad=0,rounding_size=0.0012',transform=fig.transFigure,
             facecolor='#D1D3D4',edgecolor='none')
        fig.add_artist(sidebar)
        text(fig,568,(y0+y1)/2,label,24,ha='center',rotation=90,linespacing=.9)
        for j,y in enumerate(ys):
            row=DATA['rows'][start+j]
            text(fig,738,y,row['label'],18.3,ha='right')
            for x,key,lo,hi in [(749,'nuclei',200,7827),(837,'genes',7349,21743)]:
                color=TABLE_CMAP(np.clip((row[key]-lo)/(hi-lo),0,1))
                _figrect(fig,x,y-rowheight/2,77,rowheight,color)
                text(fig,x+38.5,y,f"{row[key]:,}",18.2,ha='center',color='#141414')

        allax=_styled_axis(fig,(932,y0,214,y1-y0+4),'B_all_'+str(start),ys,y0,y1+4,(-.006,.127))
        normax=_styled_axis(fig,(1185,y0,213,y1-y0+4),'B_normalized_'+str(start),ys,y0,y1+4,(-1.35,6.25))
        degax=_styled_axis(fig,(1422,y0,193,y1-y0+4),'B_DEGs_'+str(start),ys,y0,y1+4,(-19,33))
        allax.set_xticks([0,.04,.08,.12],['0','0.04','0.08','0.12'])
        normax.set_xticks([0,4],['0','+400%'])
        normax.set_xticks([2,6],minor=True)
        normax.tick_params(axis='x',which='minor',length=2,width=.5)
        degax.set_xticks([-10,0,20],['-10','0','20'])
        degax.set_xticks([10,30],minor=True)
        degax.tick_params(axis='x',which='minor',length=2,width=.5)
        degax.axvline(0,color='#595959',lw=.7,ls=(0,(8,4)),zorder=0)
        if start==0:
            for ax in [allax,normax,degax]:
                ax.spines['bottom'].set_visible(False)
                ax.tick_params(axis='x',which='both',bottom=False,labelbottom=False)
        else:
            allax.set_xlabel('Proportion',fontsize=20*PT,labelpad=2)
            normax.set_xlabel('Proportion',fontsize=20*PT,labelpad=2)
            degax.set_xlabel('Gene count',fontsize=20*PT,labelpad=2)

        for j,y in enumerate(ys):
            i=start+j;row=DATA['rows'][i]
            for group,offset,color in [('wt',-4.0,WT),('het',4.0,HET)]:
                val,err=row[group],row[group+'_err']
                allax.barh(y+offset,val,height=6.3,color=color,edgecolor='#4C4C4C',lw=.6,zorder=1)
                allax.errorbar(val,y+offset,xerr=err,fmt='none',color='#191919',lw=.65,capsize=0,zorder=2)
                pts=_display_points(row,i,group)
                jitter=np.array([-.7,.1,.45,-.5,.7,-.3,.25,-.2])[:len(pts)]
                allax.scatter(pts,y+offset+jitter,s=(3.3*PT)**2,c='#141414',linewidths=0,zorder=3)
                for k,v in enumerate(pts):
                    exported.append({'row':row['label'],'group':group,'display_point':k+1,'proportion':float(v),'source':'illustrative_display_only'})
            if row.get('all_star'):
                xpos={2:.127,4:.081,5:.116,8:.087,10:.124,14:.074}[i]
                allax.text(xpos,y+3,'*',fontsize=28*PT,fontweight='bold',color=RED,ha='left',va='center',clip_on=False)

            val,err=row['normalized'],row['norm_err']
            normax.barh(y,val,height=15.3,color=HET,edgecolor='#4C4C4C',lw=.6,zorder=1)
            normax.errorbar(val,y,xerr=err,fmt='none',color='#111111',lw=.65,capsize=1.0,zorder=2)
            p=np.array([val-err*.85,val-err*.12,val+err*.15,val+err*1.3])
            if i in [0,1,2,3,7,12,15,18]:
                p[0]=min(-.4,val-err*2.7)
                p[-1]=val+err*2.55
            normax.scatter(p,y+np.array([-.5,.2,.5,-.25]),s=(3.3*PT)**2,c='#111111',lw=0,zorder=3)
            for k,v in enumerate(p):
                exported.append({'row':row['label'],'group':'het_normalized','display_point':k+1,
                    'proportion':float(v),'source':'illustrative_normalized_display_only'})
            if row.get('norm_star'):
                xpos=2.35 if i==2 else .25
                normax.text(xpos,y+4,'*',fontsize=28*PT,fontweight='bold',color=RED,ha='left',va='center')
            for key,color in [('deg_wt',WT),('deg_het',HET)]:
                if row.get(key):
                    degax.barh(y,row[key],height=15.3,color=color,edgecolor='#4C4C4C',lw=.6,zorder=2)
    fig.add_artist(Line2D([600/W,1620/W],[1-320/H,1-320/H],transform=fig.transFigure,
                         color='#777777',lw=.65,ls=(0,(4,4))))
    return exported


if __name__=='__main__':
    from PIL import Image
    style()
    fig=plt.figure(figsize=(183/25.4,183/25.4*1882/2000))
    pts=draw_panel_b(fig)
    (BASE/'qa').mkdir(exist_ok=True)
    outfile=BASE/'qa/panel_b_full_preview.png'
    fig.savefig(outfile,dpi=226.47)
    im=Image.open(outfile)
    sx,sy=im.width/W,im.height/H
    im.crop((int(470*sx),0,int(1632*sx),int(580*sy))).save(BASE/'qa/panel_b_preview.png')
    with (BASE/'source_data/panel_b_illustrative_points.csv').open('w',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=pts[0].keys());writer.writeheader();writer.writerows(pts)
