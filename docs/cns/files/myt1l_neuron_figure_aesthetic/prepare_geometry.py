"""Recover display geometry and color from the supplied image, not cell data."""
import json
import numpy as np
from PIL import Image
from scipy import ndimage
from layout import BASE

def sample_region(ref,box,mask,n,rng,color_override=None):
    x0,y0,w,h=box
    tile=ref[y0:y0+h,x0:x0+w] if color_override is None else color_override
    yy,xx=np.where(mask)
    choice=rng.choice(len(xx),n,replace=True)
    xy=np.c_[xx[choice]+x0,yy[choice]+y0].astype(np.float32)
    xy+=rng.uniform(-.38,.38,xy.shape).astype(np.float32)
    color=tile[yy[choice],xx[choice]].astype(np.float32)/255
    return xy,color

def main():
    ref=np.asarray(Image.open(BASE/'source_data/reference.png').convert('RGB').resize((1632,1535),Image.Resampling.LANCZOS))
    rng=np.random.default_rng(20261009)
    regions={'A':(26,28,434,435),'E_inset':(50,1086,244,245),'E_zoom':(182,1110,413,420)}
    data={};counts={}
    for key,box in regions.items():
        x,y,w,h=box;ar=ref[y:y+h,x:x+w]
        lo=ar.min(2);hi=ar.max(2);spread=np.ptp(ar,axis=2)
        yy,xx=np.mgrid[y:y+h,x:x+w]
        color_override=None
        if key=='A':
            mask=(spread>13)&(lo<230)&(hi>50)
            neutral=(spread<=13)&(lo>50)&(hi<218)&(xx>301)&(xx<456)&(yy>205)&(yy<338)
            mask|=neutral
            mask&=~((xx>347)&(yy>357))
            n=95000
        elif key=='E_inset':
            mask=((hi<226)&(lo>130)&(spread<22))|((ar[:,:,0]>180)&(ar[:,:,1]<160)&(ar[:,:,2]<160))
            mask&=~((xx<144)&(yy>1268))
            mask&=~((xx>256)&(yy<1158))
            labels,num=ndimage.label(mask)
            sizes=np.bincount(labels.ravel())
            mask&=sizes[labels]>=3
            n=24000
        else:
            mask=(spread>22)&(lo<229)&(hi>55)
            mask&=~((xx>439)&(yy>1440))
            # Replace the printed path with neighboring color before drawing
            # the editable path. This changes display texture, not data.
            distance,nearest=ndimage.distance_transform_edt(~mask,return_indices=True)
            recover=(spread<=32)&(hi<130)&(distance<7)
            recover&=~((xx>439)&(yy>1440))
            color_override=ar.copy()
            color_override[recover]=ar[nearest[0][recover],nearest[1][recover]]
            mask|=recover
            n=130000
        xy,c=sample_region(ref,box,mask,n,rng,color_override)
        data[key+'_xy']=xy;data[key+'_color']=c
        counts[key]={'display_samples':n,'foreground_pixels':int(mask.sum()),'box':list(box)}
    np.savez_compressed(BASE/'source_data/display_geometry.npz',**data)
    note={'kind':'Reference-image display-geometry resampling','biological_observations':False,
          'original_nuclei_recovered':False,'seed':20261009,'design_resolution':[1632,1535],
          'method':'Foreground pixel masks, local color sampling, subpixel jitter; no scientific embedding inference.',
          'panels':counts,'integrity':'A/E retain displayed geometry and local color. Neutral text excluded with spatial masks. The E dark printed trajectory is replaced by neighboring foreground colors before drawing an editable vector trajectory. Pseudotime colors are image colors, not inferred biological pseudotime.'}
    (BASE/'source_data/geometry_provenance.json').write_text(json.dumps(note,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(counts))

if __name__=='__main__':main()
