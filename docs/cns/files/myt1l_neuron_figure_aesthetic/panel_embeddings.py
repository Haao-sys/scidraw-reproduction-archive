"""Reference-derived display point clouds; annotations are editable vectors."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,PathPatch,FancyArrowPatch
from matplotlib.path import Path
from scipy.interpolate import make_interp_spline
from layout import BASE,W,H,PT,WT,HET,text,axes,canvas_axis

def load_geometry():
    with np.load(BASE/'source_data/display_geometry.npz',allow_pickle=False) as f:
        return {k:f[k] for k in f.files}

def points(fig,data,key,box,size):
    ax=canvas_axis(fig,box,key+' | image-derived display points')
    xy=data[key+'_xy']
    ax.scatter(xy[:,0],xy[:,1],s=size,c=data[key+'_color'],edgecolors='none',rasterized=True)
    return ax

def umap_arrows(fig,x,y,scale=1):
    a=canvas_axis(fig,(x-5,y-53*scale,66*scale,75*scale),'UMAP direction arrows')
    for end in [(x+48*scale,y),(x,y-49*scale)]:
        a.annotate('',xy=end,xytext=(x,y),arrowprops=dict(arrowstyle='->',lw=.6,mutation_scale=4,shrinkA=0,shrinkB=0))
    text(fig,x+24*scale,y+18*scale,'UMAP1',18*scale,ha='center')
    text(fig,x-15*scale,y-27*scale,'UMAP2',18*scale,ha='center',rotation=90)

def draw_panel_a(fig,data):
    points(fig,data,'A',(26,28,434,435),.12)
    umap_arrows(fig,57,446)
    text(fig,378,389,'36 clusters',23)
    text(fig,354,418,'98,797 nuclei',23)
    bar=canvas_axis(fig,(352,432,143,70),'A | reference sample-count key')
    for label,y,n,c in [('WT',443,8,WT),('Het',465,4,HET)]:
        text(fig,359,y,label,18)
        step=8.1 if label=='WT' else 11.2
        for i in range(n):
            bar.add_patch(Rectangle((392+i*step,y-8),step,15,facecolor=c,edgecolor='#444444',linewidth=.4))
        text(fig,392+n*step+4,y,'n='+str(n),18)
    bar.plot([392,459],[478,478],c='#333333',lw=.55)
    for xx in [392,451]:bar.plot([xx,xx],[478,484],c='#333333',lw=.55)
    text(fig,392,493,'0',18,ha='center');text(fig,451,493,'50k',18,ha='center')

def draw_panel_e(fig,data):
    points(fig,data,'E_inset',(50,1086,244,245),.07)
    umap_arrows(fig,90,1316,.85)
    points(fig,data,'E_zoom',(182,1110,413,420),.19)
    overlay=canvas_axis(fig,(150,1090,457,442),'E | trajectory and zoom connectors')
    contour=np.array([[170,1292],[187,1266],[194,1247],[211,1234],[213,1207],
        [238,1184],[247,1175],[238,1167],[245,1155],[260,1155],[270,1170],
        [270,1188],[282,1212],[289,1236],[280,1250],[258,1259],[234,1267],
        [222,1264],[214,1270],[221,1282],[210,1289],[186,1296],[170,1292]])
    overlay.plot(contour[:,0],contour[:,1],c='#555555',lw=.6,ls=(0,(5,4)))
    overlay.plot([263,469],[1159,1114],c='#555555',lw=.55,ls=(0,(5,5)))
    overlay.plot([171,178],[1297,1500],c='#555555',lw=.55,ls=(0,(5,5)))
    text(fig,277,1138,'Excitatory neurons',24,rotation=12,rotation_mode='anchor')
    control=np.array([[496,1150],[505,1187],[512,1231],[509,1266],[493,1306],
        [464,1328],[422,1335],[385,1337],[348,1360],[316,1399],
        [294,1440],[282,1477],[294,1490],[327,1501]])
    distance=np.r_[0,np.cumsum(np.linalg.norm(np.diff(control,axis=0),axis=1))]
    sm=make_interp_spline(distance,control,k=3)(np.linspace(0,distance[-1],280))
    overlay.plot(sm[:,0],sm[:,1],c='#262626',lw=2.2,ls=(0,(2.0,2.2)),solid_capstyle='butt',dash_capstyle='butt')
    overlay.add_patch(FancyArrowPatch((310,1497),(338,1505),arrowstyle='-|>',mutation_scale=15,
                           linewidth=1.7,color='#222222'))
    text(fig,460,1465,'Pseudotime',21)
    ax=axes(fig,(474,1479,84,25),'E | pseudotime color scale')
    ax.imshow(np.linspace(0,1,256)[None,:],cmap='plasma',aspect='auto',interpolation='nearest');ax.axis('off')
    text(fig,478,1519,'0',19,ha='center');text(fig,550,1519,'30',19,ha='center')

