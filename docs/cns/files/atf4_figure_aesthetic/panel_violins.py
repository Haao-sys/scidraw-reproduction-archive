"""Panels d–i: vector tracings of split-violin outlines in reference.png.

These are image-estimated geometry, NOT reconstructed experimental observations
or valid density estimates.  CSV stores display-axis coordinates only.
"""
from pathlib import Path
import csv
import json
import numpy as np
from PIL import Image
from scipy.ndimage import label, gaussian_filter1d
from matplotlib.patches import Rectangle
from layout import BASE, W, H, PT, CORAL, TEAL, CELL_TYPES, axes, text, simple_axis, group_legend

PANELS = {
    'd': dict(rect=(67,516,392,118), ylim=(-.14,.4), ticks=[-.1,0,.1,.2,.3,.4], title='UPR', ylabel='UPR gene-set score', title_xy=(259,503), legend_xy=(342,490)),
    'e': dict(rect=(535,516,392,118), ylim=(-.4,.6), ticks=[-.2,0,.2,.4], title='ISR', ylabel='ISR gene-set score', title_xy=(719,503), legend_xy=(797,490)),
    'f': dict(rect=(1014,516,387,118), ylim=(-.03,.31), ticks=[0,.1,.2,.3], title='DDR', ylabel='DDR gene-set score', title_xy=(1199,503), legend_xy=(1288,490)),
    'g': dict(rect=(69,769,392,115), ylim=(-.12,.16), ticks=[-.1,0,.1], title='AAT', ylabel='Amino acid transport\ngene-set score', title_xy=(266,760), legend_xy=(343,743)),
    'h': dict(rect=(536,770,393,114), ylim=(-.2,.4), ticks=[0,.2,.4], title='PACT', ylabel='Peroxidase activity\ngene-set score', title_xy=(731,760), legend_xy=(799,743)),
    'i': dict(rect=(1015,772,387,112), ylim=(-.3,.75), ticks=[-.25,0,.25,.5,.75], title='NRF2 target', ylabel='NRF2 target\ngene-set score', title_xy=(1223,760), legend_xy=(1288,743)),
}

def extract_outlines():
    """Trace each connected colored/gray violin at original raster resolution."""
    src = BASE / 'source_data' / 'reference.png'
    im = np.asarray(Image.open(src).convert('RGB')).astype(float)
    scale = im.shape[1] / W
    out = {}
    rows = []
    for key, p in PANELS.items():
        x,y,w,h = p['rect']
        lo,hi = p['ylim']
        spacing = w / 20.1
        for j,cell in enumerate(CELL_TYPES):
            guess = x+(j+.55)*spacing
            # Disjoint local windows prevent a neighbouring violin entering a path.
            x0 = round((guess-8.6)*scale)
            x1 = round((guess+8.6)*scale)
            y0 = round(y*scale)
            y1 = round((y+h-2)*scale)
            a = im[y0:y1,x0:x1]
            annotation = (a[:,:,0]>170)&(a[:,:,2]-a[:,:,1]>3)&(a[:,:,0]-a[:,:,1]>15)
            coral = (a[:,:,0]-a[:,:,1]>35)&(a[:,:,0]-a[:,:,2]>25)&(a[:,:,0]>150)&~annotation
            teal = (a[:,:,1]-a[:,:,0]>25)&(a[:,:,2]-a[:,:,0]>25)&(a[:,:,1]>130)
            boundaries = []
            for r in range(a.shape[0]):
                l = np.flatnonzero(coral[r]); rr = np.flatnonzero(teal[r])
                if len(l)>2 and len(rr)>2:
                    boundaries.append((l[-1]+rr[0])/2)
            if not boundaries:
                raise RuntimeError(f'No split boundary detected for {key}/{cell}')
            center_native = x0+float(np.median(boundaries))
            # Dark outlines connect to colored interiors and retain thin long tails.
            mask = np.min(a,axis=2)<205
            # The saturated red DDR annotation is outside the underlying distributions.
            mask &= ~annotation
            labs,n = label(mask)
            weights = np.bincount(labs[coral|teal].ravel())
            weights[0]=0
            component = labs==int(weights.argmax())
            rr,cc = np.where(component)
            rmin,rmax = int(rr.min()),int(rr.max())
            yr = np.arange(rmin,rmax+1)
            left,right = [],[]
            for r in yr:
                occupied = np.flatnonzero(component[r])
                if len(occupied):
                    left.append(max(0,center_native-(x0+occupied[0]+.15)))
                    right.append(max(0,(x0+occupied[-1]-.15)-center_native))
                else:
                    left.append(0);right.append(0)
            # Subpixel anti-alias smoothing, smaller than a source pixel.
            left = gaussian_filter1d(np.asarray(left,float),.55)
            right = gaussian_filter1d(np.asarray(right,float),.55)
            left[[0,-1]]=0;right[[0,-1]]=0
            display_y = (yr+y0)/scale
            values = hi-(display_y-y)/h*(hi-lo)
            display_center = center_native/scale
            center = (display_center-x)/spacing-.55
            arr = np.column_stack([values, left/scale/spacing, right/scale/spacing])
            out[f'{key}_{j:02d}'] = arr
            out[f'{key}_{j:02d}_center'] = np.array([center])
            for val,lw,rw in arr:
                rows.append([key,cell,j,center,val,lw,rw,'image-estimated outline; not experimental distribution'])
    dest = BASE/'source_data'
    np.savez_compressed(dest/'violin_image_outlines.npz',**out)
    with (dest/'violin_image_outlines.csv').open('w',encoding='utf-8-sig',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['panel','cell_type','category_index','center_category_unit','display_y_value','left_width_category_unit','right_width_category_unit','provenance'])
        wr.writerows(rows)
    (dest/'violin_provenance.json').write_text(json.dumps({
        'source':'reference.png', 'source_dimensions':[int(im.shape[1]),int(im.shape[0])],
        'method':'Connected-component silhouettes traced per cell type at source resolution. Coral left and teal right; dark gray tails retained. Subpixel smoothing sigma=0.55 source pixel.',
        'interpretation':'Image-estimated display geometry only. No raw measurements, sample sizes, KDEs, tests, or scientific effects have been reconstructed.',
        'panels':PANELS,
    },ensure_ascii=False,indent=2),encoding='utf-8')
    return out

def draw_violins(fig):
    path = BASE/'source_data'/'violin_image_outlines.npz'
    outlines = dict(np.load(path)) if path.exists() else extract_outlines()
    result={}
    for key,p in PANELS.items():
        x,y,w,h=p['rect']
        ax=axes(fig,x,y,w,h,name=f'panel_{key}_violin')
        ax.set_xlim(-.55,19.55)
        ax.set_ylim(*p['ylim'])
        for j,cell in enumerate(CELL_TYPES):
            arr=outlines[f'{key}_{j:02d}']
            center=float(outlines[f'{key}_{j:02d}_center'][0])
            yy,lw,rw=arr.T
            kw=dict(edgecolor='#626969',linewidth=.72*PT,zorder=2)
            ax.fill_betweenx(yy,center-lw,center,facecolor=CORAL,**kw)
            ax.fill_betweenx(yy,center,center+rw,facecolor=TEAL,**kw)
        ax.set_xticks(range(20),CELL_TYPES,rotation=90)
        ax.set_yticks(p['ticks'])
        ax.set_yticklabels([f'{v:g}' for v in p['ticks']])
        ax.set_ylabel(p['ylabel'],fontsize=13*PT,labelpad=3.5*PT)
        simple_axis(ax)
        ax.tick_params(axis='x',length=3*PT,pad=2.6*PT,labelsize=13*PT)
        ax.tick_params(axis='y',length=3*PT,pad=2.8*PT,labelsize=13*PT)
        ax.spines[['left','bottom']].set_linewidth(.95*PT)
        text(fig,*p['title_xy'],p['title'],size=13.3,ha='center')
        group_legend(fig,*p['legend_xy'],size=13,dy=18)
        result[key]=ax
    # Preserve the reference's broken rectangular highlight around RG1–RG6.
    fig.add_artist(Rectangle((1014/W,1-669/H),120/W,165/H,
                   transform=fig.transFigure,fill=False,edgecolor='#FF2449',
                   linewidth=1.65*PT,linestyle=(0,(10,17)),clip_on=False,zorder=8))
    return result

if __name__=='__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from layout import style, WIDTH_MM, HEIGHT_MM
    style()
    extract_outlines()
    fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4))
    draw_violins(fig)
    fig.savefig(BASE/'qa'/'violin_panels_preview.png',dpi=W/(WIDTH_MM/25.4))
    plt.close(fig)
    im=Image.open(BASE/'qa'/'violin_panels_preview.png')
    im.crop((0,466,1408,970)).save(BASE/'qa'/'violin_panels_crop.png')
