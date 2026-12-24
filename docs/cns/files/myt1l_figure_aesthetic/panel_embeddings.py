"""Shared, image-derived display point geometry for C/F/G/H/I."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from layout import BASE, W, H, PT, text, axes, canvas_axis, CYCLE

GENES=['Hes1','Nes','Neurog2','Eomes','Gad1','Gad2','Neurod6','Tbr1']

def load_data():
    with np.load(BASE/'source_data/embedding_display.npz',allow_pickle=False) as f:
        return {key:f[key] for key in f.files}

def embedding(fig,data,key,box,size=.07):
    ax=axes(fig,box,f'{key} | image-derived display point cloud')
    xy=data['xy']; color=data['color' if key=='C' else key+'_color']
    if key=='C':
        coords=xy; limits=(480,487)
    else:
        p=data[key+'_transform']
        coords=xy*np.array([p[0],p[1]])+np.array([p[2],p[3]])
        limits=box[2:]
    ax.scatter(coords[:,0],coords[:,1],c=color,s=size,linewidths=0,marker='o',rasterized=True)
    ax.set_xlim(0,limits[0]);ax.set_ylim(limits[1],0);ax.axis('off')
    return ax

def draw_embeddings(fig):
    data=load_data()
    embedding(fig,data,'C',(53,361,480,487),.10)
    a=canvas_axis(fig,(41,742,104,96),'C | UMAP direction arrows')
    for end in [(117,806),(71,760)]:
        a.annotate('',xy=end,xytext=(71,806),arrowprops=dict(arrowstyle='->',lw=.5,mutation_scale=4,shrinkA=0,shrinkB=0))
    text(fig,97,822,'UMAP1',17,ha='center')
    text(fig,56,781,'UMAP2',17,ha='center',rotation=90)
    embedding(fig,data,'F',(551,677,164,169),.035)
    text(fig,702,785,'Class',20)
    palette=['#67ad6f','#edc532','#1976a4','#b15b95']
    for i,(label,c) in enumerate(zip(['Progenitor','Ex Neuron','Inh Neuron','Glia'],palette)):
        ax=axes(fig,(692,796+14*i,9,9));ax.scatter([.5],[.5],s=7,c=c,linewidths=0);ax.axis('off')
        text(fig,703,801+14*i,label,14)
    labels=[('Progenitors',799,384,240),('IPCs',1047,384,244),
            ('Inhibitory Neurons',799,607,240),('Excitatory Neurons',1047,607,244)]
    for label,x,y,w in labels:
        fig.add_artist(Rectangle((x/W,1-(y+29)/H),w/W,29/H,transform=fig.transFigure,
                       facecolor='#D0D2D4',edgecolor='none'))
        text(fig,x+w/2,y+14.5,label,23,ha='center')
    for i,gene in enumerate(GENES):
        r,c=divmod(i,4);x=[800,922,1046,1171][c];y=452+223*r
        text(fig,x+58.5,y-20,gene,23,ha='center')
        embedding(fig,data,gene,(x,y,117,129),.028)
    text(fig,1419,383,'Cell cycle',23,ha='center')
    embedding(fig,data,'H',(1338,403,199,196),.025)
    for i,(label,c) in enumerate(zip(['G2M','S','G1/G0'],[CYCLE[2],CYCLE[1],CYCLE[0]])):
        a=axes(fig,(1518,409+23*i,14,14))
        a.scatter([.5],[.5],s=10,c=c,edgecolors='#444444',linewidths=.4);a.axis('off')
        text(fig,1540,416+23*i,label,23)
    text(fig,1420,623,'Myt1l',23,ha='center')
    embedding(fig,data,'I',(1338,644,199,196),.03)
    cax=axes(fig,(1548,691,17,73),'I | relative image-color key')
    cm=LinearSegmentedColormap.from_list('reference_expression',['#42145d','#463379','#365c8d','#218f8d','#24b778','#91ca70'])
    gradient=np.linspace(0,1,256).reshape(-1,1)
    cax.imshow(gradient,cmap=cm,origin='lower',aspect='auto',interpolation='nearest');cax.axis('off')
    text(fig,1556.5,682,'High',14,ha='center');text(fig,1556.5,773,'Low',14,ha='center')
    text(fig,1583,728,'Normalized\nexpression',14,ha='center',rotation=90,linespacing=1)
    return data
