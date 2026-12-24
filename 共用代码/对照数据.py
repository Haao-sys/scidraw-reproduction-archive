"""Synthetic fixtures with the input structure and panel counts of each source case."""
import numpy as np
import pandas as pd


DIST = {
    "008":(5,1,220),"009":(2,1,75),"010":(2,2,90),"011":(2,1,150),
    "066":(24,4,75),"067":(21,1,90),"108":(3,1,45),"109":(5,1,6),
    "110":(5,1,6),"111":(3,2,7),"112":(4,8,8),
    "129":(2,3,80),"130":(2,4,65),"131":(3,3,95),"132":(2,7,90),
    "133":(2,10,85),"134":(7,1,165),"135":(12,1,68),
    "138":(4,1,26),"139":(4,6,30),
}
DIST_LABELS={
    "008":["Western Europe","Central Eastern Europe","Southern Europe","Northern Europe","Central Western Asia"],
    "009":["Stages I–II","Stages III–IV"],"010":["Group A","Group B"],"011":["Group A","Group B"],
    "108":["setosa","versicolor","virginica"],"109":["Vehicle","50 µM","100 µM","50 µM ","100 µM "],
    "110":["Vehicle","50 µM","100 µM","50 µM ","100 µM "],
    "129":["Reference","Specialized"],"130":["Reference","Specialized"],
    "131":["Proband","Parent het.","Parent ref."],"132":["Active","Repressive"],
    "134":["Cold surge","Sandstorm","Typhoon","Gale","Heatwave","Rainstorm","Blizzard"],
}
DIST_FACETS={
    "010":["MCI","DE"],"111":["Control","1.0 mM SA"],
    "112":["WT","L713F","N698A","A762T","L768A","V762A","L758A","L701A"],
    "129":["Very ancient","Ancient","Recent"],
    "130":["Genome-wide","Very ancient","Ancient","Recent"],"131":["5","10","20"],
    "132":["Exc","Inh","Ast","Oli","OPC","cIMMU","Vasc"],
}
SCATTER = {
    "016":(3,1,265),"017":(3,1,360),
    "062":(3,1,1400),"063":(3,1,550),"064":(6,1,190),"065":(4,1,550),
    "068":(3,1,22),"069":(3,1,16),"070":(5,1,120),"071":(2,2,14),
    "145":(4,7,10),"146":(7,1,12),"147":(5,4,13),"148":(5,1,8),
    "149":(4,6,16),"150":(5,1,21),"151":(9,3,17),"152":(2,1,34),"172":(4,12,150),
    "166":(3,1,48),"167":(1,4,460),"168":(2,1,730),
}
SCATTER_FACETS={
    "145":["cDC","pDC","cDC1","cDC2","DC5","mDC","CD11b+"],
    "147":["EHTA","ELTA","P.95.AE","P.05.AE"],
    "149":["Mangrove","Saltmarsh","Seagrass","Mangrove (B)","Saltmarsh (B)","Seagrass (B)"],
    "167":["All IDRs","PLDs","Aromatic-rich PLDs","TFs"],
}
TREND={
    "042":(1,4,45),"093":(2,1,91),"094":(1,4,90),"095":(2,3,78),"096":(2,1,22),
    "153":(2,1,12),"154":(3,1,13),"155":(2,1,100),"156":(2,1,70),"157":(36,1,100),"159":(2,1,13),
}
TREND_FACETS={"042":["ALT","AST","GGT","HDL cholesterol"],
              "094":["S1BF","CA1","LD","CPU"],"095":["Mouse 1","Mouse 2","Mouse 3"]}
DOTS={"027":(15,10,5),"028":(15,11,1),"060":(26,12,3),"061":(26,12,3),
      "143":(30,9,4),"144":(18,16,1),"171":(10,38,2)}
HEATS={"018":(35,35),"019":(28,28),"020":(19,19),"021":(51,51),"022":(48,48),"023":(31,31),
       "024":(35,26),"025":(20,78),"026":(20,78),"045":(39,8),"046":(39,8),
       "047":(32,32),"048":(16,64),"170":(20,16)}
SETS={"036":(7,300),"037":(8,400),"038":(2,200),"043":(2,140),"044":(7,225)}
TERRA={"079":(3,110),"080":(2,86),"081":(2,67),"082":(3,23),"083":(8,6)}
BAR={"091":(9,2,2),"092":(19,7,2),"113":(18,7,1),"114":(8,3,2),
     "115":(21,6,1),"116":(21,3,1),"142":(28,3,1)}
RADIAL={"117":(7,3),"118":(7,3),"122":(55,2),"123":(57,1),"124":(50,4),"125":(42,5),
        "136":(12,1),"137":(12,1),"140":(58,5),"141":(8,6),"160":(40,5)}
RIDGE={"161":(7,3),"162":(9,6),"163":(7,4),"164":(19,1),"165":(10,4)}
PAIR_COUNTS={"029":4,"030":5,"031":7,"032":7,"033":7,"034":7,"035":12}
FLOW={"039":[4,3,14,26],"040":[5,5,22],"041":[2,6,5]}
TREE={"075":99,"076":86,"077":31,"078":60}


def seeded(code):
    return np.random.default_rng(np.random.SeedSequence([3105, int(code)]))


def named(count,prefix):
    return [f"{prefix} {i+1}" for i in range(count)]


def distribution(code,rng):
    groups,panels,n=DIST[code]
    names=DIST_LABELS.get(code,named(groups,"Group"))
    facets=DIST_FACETS.get(code,named(panels,"Panel"))
    rows=[]
    paired=rng.normal(0,.35,n)
    for i,facet in enumerate(facets):
        for j,group in enumerate(names):
            base=.65+j*.24+i*.16
            value=rng.normal(base,.26+.031*(j%5),n)+(.55*paired if code in {"138","139"} else 0)
            if code in {"008","009"}:
                value=rng.gamma(1.3+j*.36,1.03+(j%2)*.74,n)
                if code=="008":
                    value=np.clip(value,0,15)
                else:
                    value*=165
            if code in {"066","067"}:
                value=rng.normal(np.sin(.82*j+i)*(.35+(j%5)*.17),.19+(j%3)*.05,n)
            if code=="111" and i==1:
                value*=np.array([410,9,4])[j]
            if code=="108":
                value=value*1.9+3.5
            if code=="138":
                value=np.clip(.11+j*.102+paired*.32+rng.normal(0,.085,n),.008,.98)
            rows.extend((group,f"{i}-{k}",facet,f"Feature {j+1}",float(v))
                        for k,v in enumerate(value))
    return pd.DataFrame(rows,columns=["group","pair","facet","feature","value"])


def scatter(code,rng):
    g,p,n=SCATTER[code]
    groups=named(g,"Group")
    facets=SCATTER_FACETS.get(code,named(p,"Panel"))
    rows=[]
    for i,f in enumerate(facets):
        for j,k in enumerate(groups):
            x=rng.normal(j*.32-1+i*.22,.68,n)
            y=.83*x+rng.normal(0,.40+.08*j,n)+j*.08
            if code in {"016","017"}:
                x=10**rng.normal(6.1+.44*j,.30,n)
                y=.015*x**.86*10**rng.normal(.0,.075,n)
            if code in {"068","069","070","071","168"}:
                x=rng.normal((j-1)*1.16,.38+.08*(j%2),n)
                y=rng.normal(np.sin(j+i)*.55,.42,n)+.17*x
            if code in {"062","063","064","065"}:
                x=rng.normal((j-(g-1)/2)*.81,.48 if j%2 else .81,n)
                y=.81*x+rng.normal(0,.31+j*.039,n)
            if code=="145":
                x=np.full(n,i)+rng.normal((j-1.5)*.13,.044,n)
                y=np.abs(rng.normal(1400+260*j+105*i**1.27,420,n))
            if code in {"146","150"}:
                x=rng.normal(.35+j*.21,.15,n)+(2.29 if code=="150" else 0)
                y=(x-x.min())*440+rng.normal(125+28*j,35,n)
            if code=="148":
                x=rng.uniform(-.85,.8,n)*84
                y=x*.005+rng.normal(0,.038,n)
            if code=="149":
                x=np.linspace(1,30,n)+rng.uniform(-1,1,n)
                y=(220+(i%3)*60)*np.exp(-(.012+j*.008)*x)+rng.normal(0,17,n)
                if i>=3:
                    y*=.70
            if code=="151":
                x=np.full(n,j)+rng.normal(0,.14,n)
                y=rng.normal(0,1.25,n)
            if code=="152":
                x=rng.normal(-.16+.35*j,.55,n)
                y=.75*x+rng.normal(.08,.30,n)
            if code=="166":
                x=rng.normal(.40+j*.18,.22,n)
                y=.8*x+(.16-j*.19)+rng.normal(0,.14,n)
            if code=="167":
                x=rng.gamma(3,.37,n)
                y=10**rng.normal(2.17+.07*i,.17,n)
            if code=="172":
                x=rng.normal((j-1.5)*.30,1.+.07*i,n)
                y=rng.normal(0,.1,n)
            sizes=np.clip(rng.gamma(2.,13.,n),6,135)
            index=np.argsort(np.abs(x)+.75*np.abs(y))[-3:]
            tags={idx:f"G{i+1}{j+1}{idx:02}" for idx in index}
            rows.extend((a,b,k,f,size,tag,.10+.07*rng.random(),.12+.10*rng.random())
                        for a,b,size,tag in zip(x,y,sizes,[tags.get(t,"") for t in range(n)]))
    return pd.DataFrame(rows,columns=["x","y","group","facet","size","label","xerr","yerr"])


def trend(code,rng):
    g,p,n=TREND[code]
    groups=named(g,"Series")
    panels=TREND_FACETS.get(code,named(p,"Panel"))
    rows=[]
    for i,f in enumerate(panels):
        for j,k in enumerate(groups):
            t=np.linspace(0,1,n)
            x=t*50
            y=(.5+j*.47)+(.3+i*.07)*np.sin(x/7+j)+rng.normal(0,.06,n)+t*.29
            lo=.13+.10*np.abs(np.sin(x/12+j))
            if code=="042":
                x=t*(78+33*i)
                y=.78+.51*(1-np.exp(-x/(16.+4*i)))+t**3*.43
                if i==3:
                    y=.96+.31*x/x.max()+.9*(t-.5)**2
                lo=.08+.4*(t-.25)**2
            if code in {"093","094","095"}:
                x=t*(120 if code=="095" else 40 if code=="094" else 50)
                y=.34*(j+1)+.5*np.tanh((t-.16)*12)+.14*np.sin(16*t+j)
                if code=="094":
                    x-=10
                    y=3.35+.10*i+.18*np.tanh((.5-t)*10)+rng.normal(0,.08,n)
                elif code=="093":
                    y=1+j*2.1+1.8*np.exp(-((t-.26-.43*j)/.091)**2)-1.4*np.exp(-((t-.51)/.12)**2)
                    y+=rng.normal(0,.32,n)
            if code=="096":
                x=np.linspace(-15,120,n)
                y=np.where(x<0,0,(1-np.exp(-x/(17+11*j)))*(24+13*j))
                lo=.3+(y>3)*.72
            if code=="153":
                x=10**(-9+4.1*t+j*.55)
                y=.28/(1+np.exp(-(np.log10(x)+5.15+j*.86)*3))
                lo*=.05
            if code=="154":
                x=t*4
                y=(41-11*j)*x*np.exp(1-x)*(1+.04*np.sin(x*2))
                lo*=2
            if code=="155":
                x=660+t*190
                y=(4.+3.6*j)*np.exp(-((x-794)/11)**2)+(.74+.18*j)*np.exp(-((x-689)/6)**2)
                y=np.clip(y+rng.normal(0,.05,n),0,None)
                lo*=.5
            if code=="156":
                x=np.arange(n)
                y=(2.28*np.sqrt(t)-.53 if j==0 else .10-.97*np.sqrt(t))+rng.normal(0,.097,n)
                lo*=.49
            if code=="157":
                x=10**(1+t*5)
                y=.095*np.exp(-(np.log10(x)-(1+j*.135))**2/(.83+j*.012))*(1-.008*j)
                lo*=0
            if code=="159":
                x=np.arange(n)
                y=25+t*(21-8*j)+.45*np.sin(t*6)
                lo=.62+j*.32+t*.36
            rows.extend((a,b,b-d,b+d,k,f) for a,b,d in zip(x,y,lo))
    return pd.DataFrame(rows,columns=["x","y","lower","upper","group","facet"])


def matrix(code,rng):
    n,m=HEATS[code]
    rows=[f"Row {i+1:02}" for i in range(n)]
    cols=[str(i+1) for i in range(m)]
    if code in {"025","026"}:
        rows=list("ACDEFGHIKLMNPQRSTVWY")
    if code in {"018","019","020","021","022","023","047"}:
        rows=[f"V{i+1:02}" for i in range(n)]
        cols=rows.copy()
    modules=np.sin(np.arange(n)[:,None]/(1+n/11))*np.cos(np.arange(m)[None,:]/(1+m/8))
    arr=np.clip(.56*modules+rng.normal(0,.30,(n,m)),-1,1)
    if code in {"018","019","020","021","022","023","047"}:
        arr=(arr+arr.T)/2
        np.fill_diagonal(arr,1)
    if code in {"025","026"}:
        arr=np.clip(rng.normal(0,.21,(n,m))+.70*(rng.random(m)[None,:]>.91)+.25*modules,-1,1.6)
    if code in {"045","046"}:
        arr*=.52
        arr[rng.random(arr.shape)<.35]*=.14
    if code in {"047","048"}:
        arr=np.abs(arr)*2.9
    if code=="170":
        arr=np.clip(np.rint((1+arr)*8),1,20)
    return pd.DataFrame([(row,col,v,"*" if abs(v)>.49 and k%3==0 else "")
                         for i,row in enumerate(rows) for k,(col,v) in enumerate(zip(cols,arr[i]))],
                        columns=["row","column","value","mark"])


def dots(code,rng):
    n,m,modules=DOTS[code]
    rows=[f"Gene {i+1:02}" for i in range(n)]
    cols=[f"C{i+1:02}" for i in range(m)]
    if code=="144":
        rows=[str(i+1) for i in range(n)]
        cols=[f"L{i//3+2}{chr(97+i%3)}" for i in range(m)]
    out=[]
    for i,f in enumerate(rows):
        for j,c in enumerate(cols):
            fraction=np.clip(rng.beta(.85,3.5)+.21*np.exp(-((j-2*i/m-.7)/1.6)**2),0,1)
            value=rng.normal(np.sin(i/4+j/2)*.11,.22)+.8*fraction
            if code=="144" and abs((i+.5)/n-(j+.5)/m)>.36:
                continue
            if code=="171" and rng.random()>.25:
                continue
            module=("Condition A" if i < n//2 else "Condition B") if code=="171" else f"Module {1+i*modules//n}"
            out.append((module,f,c,fraction,value))
    frame=pd.DataFrame(out,columns=["module","feature","column","fraction","value"])
    if code=="171":
        composition=rng.dirichlet([.45,.55,.65],size=len(frame))
        for i in range(3):
            frame[f"part_{i+1}"]=composition[:,i]
    return frame


def composition(code,rng):
    n,ng,nf=BAR[code]
    rows=[]
    for f in range(nf):
        for j in range(n):
            rough=rng.dirichlet(np.ones(ng)*.73)
            if code in {"113","114"}:
                rough=rng.dirichlet(np.r_[6.+2*np.sin(j),np.ones(ng-1)*.82])
            if code=="116":
                rough=np.rint(rough*(4+int(27*(j/n)**2.5)))
            for k,v in enumerate(rough):
                rows.append((f"Sample {j+1:02}",f"Class {k+1}",v,f"Group {f+1}",f"Group {f+1}"))
    return pd.DataFrame(rows,columns=["sample","category","value","group","facet"])


def sets(code,rng):
    n,items=SETS[code]
    rows=[]
    for i in range(items):
        include=rng.uniform(size=n)<np.linspace(.53,.17,n)
        if not include.any():
            include[rng.integers(0,n)]=True
        rows.extend((f"ID{i+1:03}",f"Set {j+1}") for j,included in enumerate(include) if included)
    return pd.DataFrame(rows,columns=["item","set"])


def ternary(code,rng):
    groups,n=TERRA[code]
    weights=np.array([[7,2,2],[2,7,2],[2,2,7]])
    records=[]
    for i in range(groups):
        shape=weights[i%3] if code in {"079","082"} else [2.4+i*.24,3.3,2.8]
        values=rng.dirichlet(shape,n)
        if code in {"080","081"}:
            values=values*.40+np.array([.21,.28,.11])
        counts=rng.gamma(2.0,24,n)
        records.extend((*v,f"Group {i+1}",c,35+i*15+rng.uniform(0,28)) for v,c in zip(values,counts))
    return pd.DataFrame(records,columns=["A","B","C","group","size","age"])


def radial(code,rng):
    n,m=RADIAL[code]
    labels=named(n,"Sector")
    treatments=named(m,"Group")
    frame=[]
    for i,label in enumerate(labels):
        for j,group in enumerate(treatments):
            if code=="122" and j!=int(i>=n//2):
                continue
            if code=="124" and j!=i%len(treatments):
                continue
            value=max(.05,.48+.16*np.sin(i*.64+j*.28)+rng.normal(0,.12))
            if code=="123":
                value=.64+.30*np.sin(i/max(1,n)*np.pi*1.2)+.10*rng.uniform(0,1)
            err=rng.uniform(.021,.085)
            frame.append((label,group,value,value-err,value+err,err))
    data=pd.DataFrame(frame,columns=["label","group","value","lower","upper","error"])
    data["sample"]=data.label
    data["category"]=data.group
    return data


def ridge(code,rng):
    g,p=RIDGE[code]
    rows=[]
    for i in range(p):
        for j in range(g):
            values=rng.normal(.62*j+.36*np.sin(i+j),.31+.1*(j%3),105)
            if code in {"162","163"}:
                values=rng.normal(2.1+.19*i-.18*(j%3),.18+.037*(j%4),100)
                if j%5==0:
                    values[:32]+=.67
            if code=="164":
                values=rng.normal(-.02+.003*j,.0019+(j%3)*.0006,130)
            rows.extend((f"G{j+1:02}",v,f"Panel {i+1}") for v in values)
    return pd.DataFrame(rows,columns=["group","value","facet"])


def flows(code,rng):
    levels=FLOW[code]
    layers=[[f"{chr(65+i)}{j+1}" for j in range(n)] for i,n in enumerate(levels)]
    rows=[]
    masses=rng.dirichlet(np.ones(levels[0])*2.3)*100
    for i,(left,right) in enumerate(zip(layers,layers[1:])):
        def allocations(j):
            shape=np.full(len(right),.20)
            largest=min(len(right)-1,round((j+.5)*len(right)/len(left)-.5))
            shape[max(0,largest-1):min(len(right),largest+2)]+=1.95
            return rng.dirichlet(shape)*masses[j]
        weights=np.stack([allocations(j) for j in range(len(left))])
        keep=weights>.009
        for a,source in enumerate(left):
            for b,target in enumerate(right):
                if keep[a,b]:
                    rows.append((i,source,target,weights[a,b]))
        masses=(weights*keep).sum(axis=0)
    return pd.DataFrame(rows,columns=["stage","source","target","weight"])


def tree(code,rng):
    leaves=TREE[code]
    pending=[f"Tip {i+1:02}" for i in range(leaves)]
    rows=[]
    while len(pending)>1:
        j=int(rng.integers(0,len(pending)-1))
        parent=f"Root {len(rows)//2+1:03}"
        rows.extend(((parent,pending[j],rng.uniform(.28,1.1)),(parent,pending[j+1],rng.uniform(.28,1.1))))
        pending[j:j+2]=[parent]
    tips=pd.DataFrame({"tip":[f"Tip {i+1:02}" for i in range(leaves)],
                       "Track 1":rng.beta(.7,1.4,leaves),"Track 2":rng.beta(.7,1.4,leaves),
                       "Track 3":rng.beta(.7,1.4,leaves),"bar":rng.gamma(1.1,1.1,leaves)})
    return pd.DataFrame(rows,columns=["parent","child","length"]),tips


def make(code,base,extras):
    """Keep a renderer's supported input names available for reuse with user data."""
    rng=seeded(code)
    if code in DIST:
        return distribution(code,rng),extras
    if code in SCATTER:
        return scatter(code,rng),extras
    if code in TREND:
        return trend(code,rng),extras
    if code in DOTS:
        return dots(code,rng),extras
    if code in HEATS:
        frame=matrix(code,rng)
        if code in {"021","022"}:
            extra=frame.copy()
            extra["value"]=np.clip(frame.value*.67+rng.normal(0,.16,len(frame)),-1,1)
            extras={**extras,"second":extra}
        return frame,extras
    if code in BAR:
        return composition(code,rng),extras
    if code in SETS:
        frame=sets(code,rng)
        if code in {"043","044"}:
            rows=[(f"Gene {i:02}",f"Stage {j}",rng.uniform(-1,1)) for i in range(48) for j in range(3)]
            return pd.DataFrame(rows,columns=["row","column","value"]),{"sets":frame}
        return frame,extras
    if code in TERRA:
        return ternary(code,rng),extras
    if code in RADIAL:
        return radial(code,rng),extras
    if code in RIDGE:
        obs=ridge(code,rng)
        if code=="164":
            labels=obs.group.drop_duplicates()
            val=np.linspace(-10,11,len(labels))+rng.normal(0,.9,len(labels))
            extras={**extras,"effects":pd.DataFrame({"label":labels,"value":val})}
        return obs,extras
    if code in PAIR_COUNTS:
        n=PAIR_COUNTS[code]
        drift=rng.normal(size=(260,3))
        load=rng.uniform(-.65,.95,(3,n))
        values=drift@load+rng.normal(0,.47,(260,n))
        return pd.DataFrame(values,columns=[f"V{i+1}" for i in range(n)]),extras
    if code in FLOW:
        return flows(code,rng),extras
    if code in TREE:
        data,tips=tree(code,rng)
        return data,{"tips":tips}
    return base,extras
