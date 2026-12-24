"""Image-derived display geometry. These samples are NOT biological cells.

Fits the shared C silhouette to F/G/H/I display masks and reads local color
textures. The resulting values describe the reference image, not expression.
"""
from pathlib import Path
import json
import numpy as np
from PIL import Image
from scipy import ndimage, optimize
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
BOXES={
 'C':[53,361,480,487], 'F':[551,677,164,169],
 'Hes1':[800,452,117,129], 'Nes':[922,452,117,129],
 'Neurog2':[1046,452,117,129], 'Eomes':[1171,452,117,129],
 'Gad1':[800,675,117,129], 'Gad2':[922,675,117,129],
 'Neurod6':[1046,675,117,129], 'Tbr1':[1171,675,117,129],
 'H':[1338,403,199,196], 'I':[1338,644,199,196]}

def crop(ar,box):
    x,y,w,h=map(int,box)
    return ar[y:y+h,x:x+w,:]

def clean_mask(ar,colored=False):
    spread=np.ptp(ar,axis=2)
    if colored:
        mask=(spread>18)&(ar.min(axis=2)<232)&(ar.max(axis=2)>66)
    else:
        mask=(ar.min(axis=2)<235)&(ar.max(axis=2)>65)
    # Tiny remote points are kept in the sampled master, excluded only in fit.
    return mask

def fit_transform(xy, master_shape, target):
    th,tw=target.shape[:2]; mh,mw=master_shape
    mask=clean_mask(target)
    dt=ndimage.distance_transform_edt(~ndimage.binary_dilation(mask,iterations=1))
    tm=ndimage.binary_closing(mask,iterations=1)
    ty,tx=np.where(tm)
    # Shape overlap, with a mild scale prior to prevent collapsed solutions.
    sub=xy[::max(1,len(xy)//5500)]
    def loss(p):
        sx,sy,ox,oy=p
        xx=sub[:,0]*sx+ox; yy=sub[:,1]*sy+oy
        sampled=ndimage.map_coordinates(dt,[yy,xx],order=1,mode='constant',cval=12)
        return np.mean(np.minimum(sampled,8)**2)+.12*((sx/(tw/mw)-1)**2+(sy/(th/mh)-1)**2)
    p0=np.array([tw/mw,th/mh,0,0])
    bounds=[(p0[0]*.89,p0[0]*1.09),(p0[1]*.89,p0[1]*1.09),(-tw*.08,tw*.08),(-th*.08,th*.08)]
    fit=optimize.differential_evolution(loss,bounds,seed=17,maxiter=65,popsize=9,tol=.0008,polish=True)
    return fit.x,float(fit.fun)

def main():
    rng=np.random.default_rng(20261008)
    # Work at twice the layout grid so antialiasing details survive extraction.
    original=Image.open(BASE/'source_data/reference.png').convert('RGB')
    ref=np.asarray(original.resize((1629,1536),Image.Resampling.LANCZOS))
    ar=crop(ref,BOXES['C']); mask=clean_mask(ar,True)
    y,x=np.where(mask)
    # Display-size sampling (216,830 is merely the reference caption).
    selected=rng.choice(len(x),size=180000,replace=True)
    xy=np.column_stack([x[selected],y[selected]]).astype(np.float32)
    color=ar[y[selected],x[selected]].astype(np.float32)/255
    xy+=rng.uniform(-.43,.43,xy.shape).astype(np.float32)
    data={'xy':xy,'color':color,'master_shape':np.array(ar.shape[:2])}
    manifest={'kind':'Reference-image display-geometry reconstruction',
      'original_cells_recovered':False,'seed':20261008,'display_samples':len(xy),
      'master_box':BOXES['C'],'mask_rule':'saturation > 18, minimum channel < 232; positive-y-down display pixels',
      'color_fields':'Image color estimates only; not gene expression or cell-cycle calls.',
      'fits':{}}
    for key in BOXES:
        if key=='C':continue
        target=crop(ref,BOXES[key])
        p,loss=fit_transform(xy,ar.shape[:2],target)
        xx=xy[:,0]*p[0]+p[2]; yy=xy[:,1]*p[1]+p[3]
        valid=clean_mask(target,colored=key in ['F','H'])
        vy,vx=np.where(valid)
        tree=cKDTree(np.column_stack([vx,vy]))
        dist,ind=tree.query(np.column_stack([xx,yy]),workers=-1)
        rgb=target[vy[ind],vx[ind]].astype(np.float32)/255
        # Use nearest foreground texture only within the displayed point cloud.
        if key=='F':
            palette=np.array([[103,173,111],[237,197,50],[25,118,164],[177,91,149]])/255
            cls=((rgb[:,None,:]-palette[None,:,:])**2).sum(axis=2).argmin(axis=1)
            rgb=palette[cls].astype(np.float32)
            data['class']=cls.astype(np.int8)
        if key=='H':
            palette=np.array([[86,121,186],[250,232,77],[244,128,112]])/255
            cls=((rgb[:,None,:]-palette[None,:,:])**2).sum(axis=2).argmin(axis=1)
            rgb=palette[cls].astype(np.float32)
            data['cycle']=cls.astype(np.int8)
        data[key+'_color']=rgb
        data[key+'_transform']=p
        manifest['fits'][key]={'target_box':BOXES[key],'affine_scale_offset':p.tolist(),'mask_fit_loss':loss,
                               'nearest_texture_distance_median':float(np.median(dist))}
    np.savez_compressed(BASE/'source_data/embedding_display.npz',**data)
    (BASE/'source_data/embedding_provenance.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    fig,axs=plt.subplots(2,4,figsize=(13,7))
    for ax,key in zip(axs.ravel(),['C','F','Hes1','Eomes','Gad1','Neurod6','H','I']):
        ax.scatter(xy[::5,0],xy[::5,1],c=data['color' if key=='C' else key+'_color'][::5],s=.09,linewidths=0)
        ax.set(xlim=(0,480),ylim=(487,0),title=key); ax.set_aspect('equal');ax.axis('off')
    fig.tight_layout();fig.savefig(BASE/'source_data/embedding_QA.png',dpi=160);plt.close(fig)
    print(json.dumps({key:round(v['mask_fit_loss'],4) for key,v in manifest['fits'].items()}))

if __name__=='__main__':main()
