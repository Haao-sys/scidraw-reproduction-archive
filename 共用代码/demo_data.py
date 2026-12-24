"""Deterministic, clearly synthetic tables for input examples and smoke checks."""
from pathlib import Path
import numpy as np
import pandas as pd


def build():
    rng=np.random.default_rng(42)
    data={}
    names=["Control","Treated","Reference"]
    data["distribution"]=pd.DataFrame(
        [(g,f"P{i+1:03d}","Panel A" if i<36 else "Panel B",f"Feature {i%3+1}",
          rng.normal(1+gi*.29+(i%3)*.17,.46))
         for gi,g in enumerate(names) for i in range(72)],
        columns=["group","pair","facet","feature","value"])
    data["distribution_butterfly"]=data["distribution"].query("group != 'Reference'").copy()
    panels=["Microglia","Astrocyte","Endothelium","Mural","OPC"]
    parts=[]
    for i,name in enumerate(panels):
        effect=rng.normal(.02*i,.76,340)
        p=np.power(10.,-(2.17*abs(effect)+rng.gamma(.52,.32,len(effect))))
        parts.append(pd.DataFrame({"panel":name,"effect":effect,"p":p,"q":np.minimum(1,p*(20+i*5)),
                                   "label":[f"g{v+1}" if abs(x)>1.8 else "" for v,x in enumerate(effect)]}))
    data["differential"]=pd.concat(parts,ignore_index=True)
    data["terms"]=pd.DataFrame(
        [(direction,f"Example module {i+1}",q,"g12, g52, g117")
         for direction in ("lower","higher") for i,q in enumerate([.0003,.0032,.021,.12])],
        columns=["direction","term","q","genes"])
    data["enrichment"]=pd.DataFrame({"term":[f"Example pathway {i+1}" for i in range(12)],
        "effect":np.r_[np.linspace(-2.1,-.55,6),np.linspace(.65,2.2,6)],
        "q":np.geomspace(.00012,.32,12),"hits":rng.integers(8,41,12)})
    rank=np.arange(1,241)
    hit=np.isin(rank,[4,8,17,29,37,40,53,67,76,85,112,146,190,206])
    score=np.cumsum(np.where(hit,1/hit.sum(),-1/(~hit).sum()))
    data["ranks"]=pd.DataFrame({"rank":rank,"score":score,"hit":hit.astype(int),"metric":np.linspace(2,-2,len(rank))})
    data["matrix"]=pd.DataFrame(
        [(f"Feature {i+1}",f"Sample {j+1}",rng.normal(.22*(i%4-j%3),.55),"*" if (i+j)%7==0 else "")
         for i in range(12) for j in range(7)],columns=["row","column","value","mark"])
    common=[f"Set {i}" for i in range(1,7)]
    for key in ("square","square_second"):
        x=rng.uniform(-.6,.8,(6,6))
        x=(x+x.T)/2+np.eye(6)
        data[key]=pd.DataFrame([(a,b,x[i,j]) for i,a in enumerate(common) for j,b in enumerate(common)],
                               columns=["row","column","value"])
    marker=pd.DataFrame([(f"Module {i//4+1}",f"g{i+1}",f"C{j}",rng.beta(.72,2.8),rng.gamma(1.3,.55))
                         for i in range(12) for j in range(7)],
                        columns=["module","feature","column","fraction","value"])
    marker.loc[4,["fraction","value"]]=np.nan
    data["markers"]=marker
    x=np.linspace(-1.5,1.45,13)+rng.normal(0,.22,13)
    data["forest"]=pd.DataFrame({"label":[f"Gene {i+1}" for i in range(len(x))],"n":[6]*len(x),
                                 "estimate":x,"minimum":x-.30,"maximum":x+.26,"stat":np.geomspace(.002,.82,len(x)),
                                 "group":["Group 1"]*6+["Group 2"]*7})
    frames=[]
    for i,g in enumerate(panels):
        theta=i/len(panels)*np.pi*2
        xy=rng.normal([3.45*np.cos(theta),3.45*np.sin(theta)],[.55,.65],(360,2))
        t=pd.DataFrame(xy,columns=["x","y"])
        t["category"]=g
        t["Condition"]=rng.choice(["Control","Treated"],len(t))
        t["Batch"]=rng.choice(["A","B","C"],len(t))
        frames.append(t)
    data["embedding"]=pd.concat(frames,ignore_index=True)
    parts=[]
    for i,g in enumerate(names):
        x=rng.normal(.45*i,1.21,107)
        parts.append(pd.DataFrame({"x":x,"y":.58*x+rng.normal(.34*i,.76,len(x)),
                                   "group":g,"size":rng.uniform(.04,.45,len(x))}))
    data["scatter"]=pd.concat(parts,ignore_index=True)
    data["correlation"]=data["scatter"][["x","y","size"]].assign(
        w=data["scatter"].x*.36+rng.normal(0,.7,len(data["scatter"])))
    members=[(f"g{i+1}",cat) for i in range(90) for cat in ("Panel A","Panel B","Panel C","Panel D")
             if rng.random()<.49]
    data["sets"]=pd.DataFrame(members,columns=["item","set"])
    data["sets2"]=data["sets"][data["sets"]["set"].isin(["Panel A","Panel B"])]
    names=["A","B","C","D","E","F","G","H"]
    data["network"]=pd.DataFrame(
        [(names[i],names[j],rng.uniform(-1,1)) for i in range(len(names)) for j in range(i+1,len(names))
         if (i+j)%3!=0],columns=["source","target","weight"])
    theta=np.linspace(0,2*np.pi,len(names),endpoint=False)
    data["positions"]=pd.DataFrame({"node":names,"x":np.cos(theta),"y":np.sin(theta)})
    data["flow"]=pd.DataFrame([(0,"Start A","Middle A",38),(0,"Start A","Middle B",15),
        (0,"Start B","Middle A",18),(0,"Start B","Middle C",26),(1,"Middle A","End 1",31),
        (1,"Middle A","End 2",25),(1,"Middle B","End 2",15),(1,"Middle C","End 1",8),
        (1,"Middle C","End 3",18)],columns=["stage","source","target","weight"])
    cats=["Type A","Type B","Type C","Type D"]
    data["composition"]=pd.DataFrame(
        [(f"S{i+1}",k,int(rng.integers(10,70)),"Control" if i<3 else "Treated","Batch 1" if i%2==0 else "Batch 2")
         for i in range(6) for k in cats],columns=["sample","category","value","group","facet"])
    data["trend"]=pd.DataFrame(
        [(float(i),v,v-.18,v+.23,g,"Property A" if j==0 else "Property B")
         for j in range(2) for gi,g in enumerate(["Control","Treated"])
         for i,v in enumerate(np.sin(np.arange(7)/2)*(j+.3)+.44*gi+.17*rng.normal(0,1,7))],
        columns=["x","y","lower","upper","group","facet"])
    data["ternary"]=pd.DataFrame(rng.dirichlet([2,2.2,1.7],size=180),columns=["A","B","C"])
    data["ternary"]["group"]=rng.choice(["Class A","Class B","Class C"],len(data["ternary"]))
    data["radar"]=pd.DataFrame(
        [(f"Score {i+1}",g,float(rng.uniform(.25,1.1)),f"Panel {j+1}")
         for j in range(2) for g in ["Control","Treated"] for i in range(7)],
        columns=["axis","group","value","facet"])
    data["radar_single"]=data["radar"].query("facet == 'Panel 1'").copy()
    data["effects"]=pd.DataFrame({"label":[f"Feature {i+1}" for i in range(9)],
                                  "value":np.linspace(.3,1.65,9),"other":rng.uniform(.25,1.6,9),
                                  "lower":np.linspace(.3,1.65,9)-.12,
                                  "upper":np.linspace(.3,1.65,9)+.15})
    data["manhattan"]=pd.DataFrame([(f"C{i+1}",j*200,max(rng.beta(.2,1.2),1e-10))
                                    for i in range(7) for j in range(150)],
                                   columns=["chromosome","position","q"])
    data["tree"]=pd.DataFrame([("Root","A",.3),("Root","B",.48),("A","Tip 1",.54),
        ("A","C",.37),("C","Tip 2",.33),("C","Tip 3",.47),("B","Tip 4",.52),("B","D",.26),
        ("D","Tip 5",.41),("D","Tip 6",.27)],columns=["parent","child","length"])
    data["tips"]=pd.DataFrame({"tip":[f"Tip {i+1}" for i in range(6)],"Set 1":rng.random(6),
                               "Set 2":rng.random(6),"Set 3":rng.random(6),"bar":rng.integers(2,10,6)})
    data["spatial"]=pd.DataFrame(
        [(f"Site {i+1}",(i%4)*1.13+.14*(i//4),i//4+(i%4)*.08,k,int(rng.integers(1,20)),
          "Section A" if i<8 else "Section B") for i in range(16) for k in cats],
        columns=["site","x","y","category","value","facet"])
    data["boundary"]=pd.DataFrame({"segment":["Outline"]*5,"x":[-.45,4,4,-.45,-.45],"y":[-.4,-.4,3.6,3.6,-.4]})
    data["swimmer"]=pd.DataFrame({"subject":[f"ID {i+1}" for i in range(13)],"start":np.zeros(13),
                                 "end":np.linspace(2.8,13,13),"group":rng.choice(["Group A","Group B"],13),
                                 "event_at":np.linspace(2,9,13),"ongoing":[i%3==0 for i in range(13)]})
    data["surface"]=pd.DataFrame([(x,y,np.sin(x)*np.cos(y)+1.4*k,f"Layer {k+1}")
                                  for k in range(2) for x in np.linspace(-2,2,8)
                                  for y in np.linspace(-2,2,8)],columns=["x","y","value","layer"])
    return data


def export(root, data):
    root.mkdir(parents=True,exist_ok=True)
    for name,frame in data.items():
        frame.to_csv(root/(name+".tsv"),sep="\t",index=False,encoding="utf-8")
