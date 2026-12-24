"""Reference-derived display geometry for panels a–c.

Point coordinates and violin silhouettes are graphical reconstructions from the
supplied figure. They are not cell-level embeddings or expression observations.
All artists, including points, silhouettes, labels and rules, are redrawn.
"""
from pathlib import Path
import numpy as np
from PIL import Image
from matplotlib.patches import Polygon, Rectangle
from matplotlib import colormaps
from layout import BASE, W, H, PT, axes, text, CELL_TYPES, CONTROL, MUTANT

DATA = BASE / 'source_data' / 'top_display_geometry.npz'
GENES = ['Pax6','Emx1','Meg3','Syt1','Gad2','Nrxn3','Slc17a6',
         'Creb5','Gpc4','Eomes','Cped1','Kel','Ctss']
ROW_LINES = np.array([83.46,105.24,126.35,148.12,169.90,191.67,
                     213.44,235.22,256.33,278.10,299.88,321.65,343.42,365.20])
CENTERS = np.linspace(884.4,1325.4,20)


def build_geometry():
    """Recover display coordinates and colored primitive silhouettes only."""
    a = np.array(Image.open(BASE/'source_data'/'reference.png').convert('RGB'))
    scale = a.shape[1] / W
    delta = a.max(axis=2).astype(float)-a.min(axis=2)
    rng = np.random.default_rng(74021)
    result = {}
    for key, bounds in [('a',(40,102,350,408)), ('b',(424,94,750,411))]:
        x0,y0,x1,y1 = bounds
        ix0,iy0,ix1,iy1 = (int(t*scale) for t in bounds)
        pix = a[iy0:iy1,ix0:ix1]
        mask=(delta[iy0:iy1,ix0:ix1]>20)&(pix.max(2)>65)
        yy,xx=np.nonzero(mask)
        keep=rng.random(len(xx))<.54
        yy,xx=yy[keep],xx[keep]
        result[key+'_xy']=np.column_stack(((xx+ix0+.5)/scale,(yy+iy0+.5)/scale)).astype('float32')
        result[key+'_rgb']=(pix[yy,xx]/255.).astype('float32')
    # Each violin is a pair of outlines sampled at source pixel rows. The
    # colored body and black KDE outline are kept as separate vector paths.
    for row in range(13):
        y0,y1=ROW_LINES[row:row+2]
        for col,cx in enumerate(CENTERS):
            xmin,xmax=cx-10.75,cx+10.75
            if col == 19:
                xmax=1334.5  # exclude the right matrix frame from the KDE path
            ix0,ix1=int(xmin*scale),int(xmax*scale)+1
            iy0,iy1=int((y0+1.3)*scale),int((y1-.8)*scale)+1
            pix=a[iy0:iy1,ix0:ix1]
            pmax,pmin=pix.max(2).astype(float),pix.min(2).astype(float)
            colored=(pmax-pmin>24)&(pmax>48)
            dark=pix.mean(2)<177
            for name,mask,expand in [('body',colored,.10),('outline',dark,0.)]:
                left=[];right=[]
                for sy,rr in enumerate(mask):
                    xx=np.flatnonzero(rr)
                    if len(xx):
                        # Top/bottom inter-row rules never enter this window.
                        yy=(sy+iy0+.5)/scale
                        left.append(((xx.min()+ix0+.5)/scale-expand,yy))
                        right.append(((xx.max()+ix0+.5)/scale+expand,yy))
                if len(left)>1:
                    pts=np.array(left+right[::-1],dtype='float32')
                else:
                    pts=np.array([[cx,y0+3],[cx-.25,y1-1],[cx+.25,y1-1]],dtype='float32')
                result[f'{name}_{row}_{col}']=pts
            saturation=pmax-pmin
            valid=colored&(pmax>90)
            if valid.any():
                threshold=np.quantile(saturation[valid],.7)
                colpix=pix[valid&(saturation>=threshold)]
                color=np.median(colpix,axis=0)/255.
            else:
                color=np.array([.08,.07,.30])
            result[f'color_{row}_{col}']=color.astype('float32')
    np.savez_compressed(DATA,**result)
    return result


def draw_top(fig):
    if DATA.exists():
        with np.load(DATA) as z:
            data={key:z[key] for key in z.files}
    else:
        data=build_geometry()
    # A common display-coordinate drawing surface preserves original spacing.
    ax=axes(fig,0,0,W,465,name='top_display_geometry',off=True)
    ax.set_xlim(0,W);ax.set_ylim(465,0)
    for key in ['a','b']:
        xy=data[key+'_xy']
        ax.scatter(xy[:,0],xy[:,1],c=data[key+'_rgb'],s=(1.20*PT)**2,
                   edgecolors='none',linewidths=0,rasterized=False,zorder=2)
    # Two genotype entries with editable gene notation.
    ax.scatter([251.5,251.5],[70.7,88],s=(6.2*PT)**2,
               c=['#F8766D','#00BFC4'],edgecolors='none',zorder=3)
    text(fig,257,70.7,CONTROL,size=13.5,color='#222222')
    text(fig,257,88,MUTANT,size=13.5,color='#222222')
    text(fig,601.5,70,'Cell type cluster',size=13.5,ha='center')
    # Direct labels plus the short leaders that occur in the source figure.
    labels=[
      ('Int1',600,89,579,117),('Int3',492,117,497,145),
      ('Int2',452,184,474,201),('Mesenchyme',575,168,None,None),
      ('RG2',686,161,None,None),('RG4',632,190,None,None),
      ('Pericyte',606,219,582,242),('Other2',530,232,559,246),
      ('Other1',647,235,None,None),('RG3',716,241,None,None),
      ('Microglia',423,260,433,243),('Ext2',488,283,483,264),
      ('Neuroblast2',621,265,597,268),('RG1',737,272,722,290),
      ('Neuron',463,337,496,316),('RG6',619,338,609,318),
      ('Blood',699,366,682,349),('Ext1',496,385,522,355),
      ('Neuroblast1',563,397,575,371),('RG5',647,423,636,391)]
    for label,x,y,tx,ty in labels:
        if tx is not None:
            # Text stays separate and editable; leaders are ordinary lines.
            dx,dy=tx-x,ty-y
            f=min(1.,10/max(abs(dy),abs(dx),1))
            ax.plot([x+dx*f,tx],[y+dy*f,ty],color='#555555',lw=.38,zorder=3)
        text(fig,x,y,label,size=13.4,ha='center',color='#222222')
    # Panel c: thirteen rows, twenty columns, with reference-derived KDE forms.
    ax.add_patch(Rectangle((861.5,72.5),487,304.4,facecolor='none',
                          edgecolor='#555555',lw=.58,zorder=1))
    for yy in ROW_LINES:
        ax.plot([873.0,1336.5],[yy,yy],color='#4a4a4a',lw=.60,zorder=1)
    ax.plot([873,873],[ROW_LINES[0],ROW_LINES[-1]],color='#444444',lw=.60,zorder=1)
    ax.plot([1336.5,1336.5],[ROW_LINES[0],ROW_LINES[-1]],color='#444444',lw=.60,zorder=1)
    for row in range(13):
        for col in range(20):
            ax.add_patch(Polygon(data[f'body_{row}_{col}'],closed=True,
                facecolor=data[f'color_{row}_{col}'],edgecolor='none',zorder=2))
            ax.add_patch(Polygon(data[f'outline_{row}_{col}'],closed=True,
                fill=False,edgecolor='#363636',linewidth=.38,joinstyle='round',zorder=3))
        text(fig,853, (ROW_LINES[row]+ROW_LINES[row+1])/2,
             GENES[row],size=13.3,ha='right',fontstyle='italic',color='#222222')
    for cx,label in zip(CENTERS,CELL_TYPES):
        text(fig,cx,383,label,size=13,ha='right',va='center',rotation=90,
             rotation_mode='anchor',color='#222222')
    # Continuous legend as vector color strips, with live text and border.
    cmap=colormaps['jet']
    n=256
    for i in range(n):
        ax.add_patch(Rectangle((1246.6+99.5*i/n,38.5),99.5/n+.03,12.8,
            facecolor=cmap(i/(n-1)),edgecolor='none',zorder=3))
    ax.add_patch(Rectangle((1246.6,38.5),99.5,12.8,fill=False,edgecolor='#333333',lw=.5,zorder=4))
    for x,t in [(1246.6,'0'),(1337,'5')]:
        ax.plot([x,x],[51.3,55],color='#333333',lw=.45,zorder=4)
        text(fig,x,66,t,size=13,ha='center')
    text(fig,1296,11,'Median expression',size=13,ha='center')
    text(fig,1296,27,'in group',size=13,ha='center')
    return ax


if __name__=='__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from layout import style, WIDTH_MM, HEIGHT_MM
    style()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_top(fig)
    fig.savefig(BASE/'qa'/'top_full_canvas.png',dpi=220)
    Image.open(BASE/'qa'/'top_full_canvas.png').crop((0,0,1585,527)).save(BASE/'qa'/'top_preview.png')
