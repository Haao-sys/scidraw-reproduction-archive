"""Drawing primitives in the reference figure’s 2068 × 2698 layout coordinates."""
from functools import lru_cache
from pathlib import Path
import hashlib
import pandas as pd

import numpy as np
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Ellipse, Rectangle, FancyBboxPatch, FancyArrowPatch
from matplotlib.textpath import TextToPath
from PIL import Image, ImageOps

W, H, PPI = 2068, 2698, 250
PT = 72 / PPI
INK = '#111111'


@lru_cache(maxsize=2048)
def width(label, size, bold=False, italic=False):
    prop = FontProperties(family='Arial', size=size, weight='bold' if bold else 'regular',
                          style='italic' if italic else 'normal')
    return TextToPath().get_text_width_height_descent(str(label), prop, False)[0]


class Canvas:
    def __init__(self, root, tables):
        self.root = Path(root)
        self.tables = tables
        self.caption = dict(tables['Captions'][['item', 'text']].itertuples(index=False, name=None))
        self.image_info = tables['Images'].set_index('slot')
        self.files = dict(tables['Images'][['slot', 'file']].itertuples(index=False, name=None))
        self.types = tables['Cell_types']['cell_type'].tolist()
        self.palette = tables['Cell_types'].set_index('cell_type')['color'].to_dict()
        self.names = tables['Cell_types'].set_index('cell_type')['display_name'].to_dict()
        self.groups = tables['Samples']['group'].drop_duplicates().tolist()
        mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
                             'image.composite_image': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'mathtext.fontset': 'custom',
                             'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic',
                             'mathtext.bf': 'Arial:bold', 'axes.unicode_minus': True})
        self.fig = plt.figure(figsize=(W/PPI, H/PPI), facecolor='white')
        self.ax = self.fig.add_axes([0, 0, 1, 1], label='Figure layout')
        self.ax.set(xlim=(0, W), ylim=(H, 0), aspect='auto')
        self.ax.axis('off')

    def text(self, x, y, label, size=25, ha='left', va='center', color=INK, bold=False,
             italic=False, rotation=0, z=6, **kwargs):
        return self.ax.text(x, y, str(label), fontsize=size*PT, color=color, ha=ha, va=va,
                            fontweight='bold' if bold else 'normal', linespacing=1.04,
                            fontstyle='italic' if italic else 'normal', rotation=rotation,
                            zorder=z, **kwargs)

    def line(self, x1, y1, x2, y2, color=INK, thickness=1.8, z=2):
        self.ax.plot([x1, x2], [y1, y2], color=color, lw=thickness*PT,
                     solid_capstyle='butt', zorder=z)

    def rect(self, x, y, w, h, fill='none', edge=INK, stroke=1.7, z=2, radius=0):
        options=dict(facecolor=fill, edgecolor=edge, linewidth=stroke*PT, zorder=z)
        patch = (FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={radius}',**options)
                 if radius else Rectangle((x,y),w,h,**options))
        self.ax.add_patch(patch)

    def ellipse(self, x, y, w, h, fill='none', edge=INK, stroke=2, z=3):
        self.ax.add_patch(Ellipse((x,y),w,h,facecolor=fill,edgecolor=edge,
                                  linewidth=stroke*PT,zorder=z))

    def dots(self, x, y, diameter, colors, edge='none', stroke=0, z=4, raster=False):
        return self.ax.scatter(x,y,s=(np.asarray(diameter)*PT)**2, c=colors,
                               edgecolors=edge,linewidths=stroke*PT,zorder=z,rasterized=raster)

    def arrow(self, x1, y1, x2, y2, size=15):
        self.ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='Simple,tail_width=0.18,head_width=0.8,head_length=0.95',
                                          mutation_scale=size*PT, color=INK, linewidth=0,
                                          zorder=4, shrinkA=0,shrinkB=0))

    def picture(self, slot, x, y, w, h):
        path = self.root / self.files[slot]
        with Image.open(path) as image:
            img = ImageOps.exif_transpose(image).convert('RGBA')
            ratio = min(w/img.width, h/img.height)
            dw, dh = img.width*ratio, img.height*ratio
            left, top = x+(w-dw)/2, y+(h-dh)/2
            self.ax.imshow(np.array(img), extent=(left,left+dw,top+dh,top), aspect='auto',
                           interpolation='nearest', zorder=3)


            info = self.image_info.loc[slot]
            scale, microns = info.get('um_per_pixel'), info.get('scale_um')
            if pd.notna(scale) and pd.notna(microns):
                length = microns * ratio / scale
                if length > dw-12:
                    raise ValueError(f'{slot} 的比例尺超过图位宽度，请减小 scale_um')
                right, bottom = left+dw-6, top+dh-7
                self.line(right-length,bottom,right,bottom,'white',2.2,z=6)
                self.text(right,bottom-9,f'{microns:g} µm',15,'right',color='white',z=6)

    def rich(self, x, y, label, colors, size, vertical=False):
        # Coloured channel labels share a visual centre, even after editing.
        parts = label.split('/')
        words = [(s+('/' if i<len(parts)-1 else ''), colors[min(i,len(colors)-1)])
                 for i,s in enumerate(parts)]
        lengths = [width(s,size,True) for s,_ in words]
        pos = -sum(lengths)/2
        for (s,c), length in zip(words,lengths):
            offset = pos+length/2
            self.text(x if vertical else x+offset, y-offset if vertical else y, s,
                      size,'center',color=c,bold=True,rotation=90 if vertical else 0)
            pos += length

    def gradient(self, x, y, w, h, cmap, low, high, ticks, label, size=17):
        self.ax.imshow(np.linspace(1,0,256)[:,None],cmap=cmap,vmin=0,vmax=1,
                       extent=(x,x+w,y+h,y),aspect='auto',zorder=3,interpolation='bilinear')
        self.rect(x,y,w,h,edge=INK,stroke=1,z=4)
        for value in ticks:
            pos=y+h*(high-value)/(high-low)
            self.line(x+w-4,pos,x+w,pos,thickness=1,z=4)
            self.text(x+w+12,pos,f'{value:g}'.replace('-','−'),size)
        if label:self.text(x+w/2,y-15,label,size,'center')

