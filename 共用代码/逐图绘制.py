"""Dispatch all charts through their original-reference case configuration."""
from pathlib import Path

from matplotlib import pyplot as plt
import numpy as np
import pandas as pd

import 对照数据 as samples
from 对照基础 import grouped, order, palette
from 对照分布 import distribution, mirrored_violin, ridge, trend
from 对照组成 import bar, rings, set_figure
from 对照散点 import plot_linkage, plot_pairs, scatter
from 对照矩阵 import dots, heat
from 对照统计 import forest, volcano
from 对照结构 import arcs, flow, make_network, map_inputs, maps, network_with_volcano, radar, swimmer, ternary
from registry import TEMPLATES
from structures import tree_tracks


PATH=Path(__file__).with_name("逐图对照.tsv")
LAYOUTS={}
for line in PATH.read_text(encoding="utf-8").splitlines():
    key,renderer,note=line.split("\t",2)
    LAYOUTS[key]=(renderer,note)
NEW={key for key,(renderer,_) in LAYOUTS.items() if renderer!="existing"}


def fixture(profile,data,extras):
    code=profile["case"]
    family=LAYOUTS[code][0]
    rng=samples.seeded(code)
    if code=="090":
        rows=[(f"Feature {i+1:02}",f"Group {j+1}",value) for i in range(13)
              for j in range(2) for value in rng.normal((j-.5)*.35+.2*np.sin(i),.21+i*.018,78)]
        return pd.DataFrame(rows,columns=["feature","group","value"]),extras
    if family=="maps":
        return map_inputs(code,data,extras,rng)
    if family=="network":
        if code in {"055","105"} and "genes" in extras:
            n=1700 if code=="055" else 2100
            x=rng.normal(0,.73,n)
            p=np.clip(rng.gamma(1.32,.90,n)+np.maximum(x if code=="055" else abs(x),0)*rng.gamma(1.3,2.6,n),0,14)
            if code=="055":
                p=np.clip(p*23,0,305)
            q=10.**(-p)
            genes=pd.DataFrame({"effect":x,"q":q,"p":q})
            extras={**extras,"genes":genes}
        return make_network(code,rng),extras
    if family=="radar":
        n=13 if code=="005" else 21
        groups=["D1","D2"] if code=="005" else ["Measure A","Measure B","Difference"]
        keys=[f"Axis {i+1:02}" for i in range(n)]
        rows=[]
        for j,name in enumerate(groups):
            signal=np.clip(.31+.21*np.sin(np.arange(n)*(.94+.2*j)+j)+rng.normal(0,.12,n),.09,.91)
            rows.extend((label,name,v) for label,v in zip(keys,signal))
        return pd.DataFrame(rows,columns=["axis","group","value"]),extras
    if family=="forest":
        n={"087":22,"088":23,"089":15}[code]
        groups=2 if code=="088" else 1
        rows=[]
        for j in range(groups):
            for i in range(n):
                val=(i-n/2)*.043+rng.normal(0,.12)+j*.083
                e=rng.uniform(.06,.25)
                lo,hi=val-e,val+e
                if code!="087":
                    val,lo,hi=np.exp([val,lo,hi])
                rows.append((f"Variable {i+1:02}",str(rng.integers(94,1120)),val,lo,hi,"—",f"Group {j+1}"))
        return pd.DataFrame(rows,columns=["label","n","estimate","minimum","maximum","stat","group"]),extras
    if family=="swim":
        n={"084":39,"085":29,"086":23}[code]
        rows=[]
        for i in range(n):
            length=rng.uniform(7,75)*(20 if code=="086" else 1)
            rows.append((f"P{i+1:02}",0,length,f"Group {i%3+1}",length*rng.uniform(.08,.96),i%5==0))
        return pd.DataFrame(rows,columns=["subject","start","end","group","event_at","ongoing"]),extras
    if family=="volcano":
        n=1200 if code in {"050","056","057"} else 450
        effect=rng.normal(.06,.71,n)
        severity=rng.gamma(1.19,1.10,n)+.81*abs(effect)
        if code=="051":
            severity=np.minimum(74,rng.gamma(.82,1.6,n)+(abs(effect)*3.2)**2.05)
            effect-=.08
        q=10**(-severity)
        most=set(np.argsort(abs(effect)*severity)[-11:])
        genes=[f"G{i+1:04}" if i in most else "" for i in range(n)]
        return pd.DataFrame({"panel":"Comparison","effect":effect,"p":q,"q":q,"label":genes}),extras
    if code=="072":
        data=data.copy()
        n=9
        recurrence=[]
        for j in range(n):
            t=2*np.pi*j/n
            circle=np.c_[rng.normal(np.cos(t)*3.25,.57,270),rng.normal(np.sin(t)*2.82,.51,270)]
            recurrence.extend((x,y,f"Cell {j+1}",["Case","Control"][k%2],f"Batch {k%3+1}")
                              for k,(x,y) in enumerate(circle))
        return pd.DataFrame(recurrence,columns=["x","y","category","Condition","Batch"]),extras
    return samples.make(code,data,extras)


def render(fig,profile,data,extras):
    code=profile["case"]
    family=LAYOUTS[code][0]
    if code=="090":
        mirrored_violin(fig,profile,data)
        return fig
    if family=="flow":
        flow(fig,profile,data)
        return fig
    if family=="trees":
        plt.close(fig)
        parsed=tree_tracks(data,tips=extras.get("tips"),bars=code=="076",radial=True,
                           cmap={"075":"Oranges","076":"RdBu","077":"RdPu","078":"YlGnBu"}[code])
        axes=parsed.axes
        if axes:
            a=axes[0]
            if code in {"075","077","078"}:
                texts=[t for t in a.texts if t.get_text()!="Tip scores"]
                if len(texts)>46:
                    for j,t in enumerate(texts):
                        t.set_visible(j%3==0)
                colors=palette(profile,7)
                segments=list(a.lines)
                if code=="075":
                    for j,line in enumerate(segments):
                        line.set_color(colors[min(6,j*7//max(1,len(segments)))])
                        line.set_alpha(.86)
                if code in {"077","078"}:
                    bottom=.20
                    for j,c in enumerate(colors):
                        a.bar(.35+(j+.5)*(2*np.pi-.54)/len(colors),.69,width=(2*np.pi-.54)/len(colors)*.88,
                              bottom=bottom,color=c,lw=0,alpha=.12,zorder=-2)
                    tip_angles=[float(t.get_position()[0]) for t in texts[::max(1,len(texts)//31)]]
                    a.scatter(tip_angles,[.78]*len(tip_angles),s=7,color="#464A57",lw=0,zorder=4)
        return parsed
    if family=="spatial":
        plt.close(fig)
        return TEMPLATES[profile["template"]].function(data)
    if code=="035" and {"source","target","weight"}.issubset(data):
        labels=order(pd.concat([data.source,data.target]))
        square=pd.DataFrame(np.eye(len(labels)),index=labels,columns=labels)
        for r in data.itertuples():
            square.loc[r.source,r.target]=square.loc[r.target,r.source]=np.clip(r.weight,-1,1)
        plot_linkage(fig,profile,square)
        return fig
    if code=="144" and not {"feature","column","fraction","value"}.issubset(data):
        d=data.copy()
        d["feature"]=d.y.round(1).astype(str)
        d["column"]=d.x.round(1).astype(str)
        d["fraction"]=(d.get("size",pd.Series(1,index=d.index))/max(1.,d.get("size",pd.Series(1,index=d.index)).max())).clip(0,1)
        d["value"]=d["fraction"]
        data=d
    if code=="143" and not {"feature","column","fraction","value"}.issubset(data):
        d=data.copy()
        d["feature"]=d.site
        d["column"]=d.category
        d["fraction"]=(d.value/max(d.value.max(),1e-9)).clip(0,1)
        data=d
    if code=="137" and "label" not in data and "group" in data:
        data=data.groupby("group",sort=False).value.agg(["median","std"]).reset_index()
        data=data.rename(columns={"group":"label","median":"value"})
        data["lower"]=data.value-data["std"].fillna(0)
        data["upper"]=data.value+data["std"].fillna(0)
    if family=="set":
        result=set_figure(fig,profile,data)
        if result is not fig:
            plt.close(fig)
        return result
    if family=="dots":
        result=dots(fig,profile,data)
        if result is not None:
            plt.close(fig)
            return result
        return fig
    if family=="network":
        if code in {"055","105"}:
            network_with_volcano(fig,profile,data,extras)
        else:
            arcs(fig,profile,data)
        return fig
    if family in {"ridge","rings","heat","bar","maps","volcano"}:
        call={"ridge":ridge,"rings":rings,"heat":heat,"bar":bar,"maps":maps,"volcano":volcano}[family]
        call(fig,profile,data,extras)
    else:
        call={"distribution":distribution,"trend":trend,"pairs":plot_pairs,"scatter":scatter,
              "density":scatter,"radar":radar,"ternary":ternary,"swim":swimmer,"forest":forest}[family]
        call(fig,profile,data)
    return fig
