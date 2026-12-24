"""Reference-matched QC panels. All values are explicitly synthetic examples."""
import json
import numpy as np
import pandas as pd
from layout import axes,text,PT,BASE
BLUE=['#C6DAEC','#6AACD6','#04539C']
GROUPS=['WT','Het','KO']

def _save():
    out=BASE/'source_data';out.mkdir(exist_ok=True)
    data={'status':'Synthetic illustrative data; not inferred experimental measurements','nuclei':{'WT':[24500,22500,29300],'Het':[22900,23800,25900],'KO':[18300,29200,28930]}}
    (out/'qc_demo_metadata.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    pd.DataFrame([(g,i+1,v) for g,vs in data['nuclei'].items() for i,v in enumerate(vs)],columns=['genotype','replicate','nuclei']).to_csv(out/'qc_demo_nuclei.csv',index=False)
    return data

def draw_panel_b(fig):
    data=_save();rng=np.random.default_rng(1414)
    ax=axes(fig,(997,60,142,220),'B_Nuclei')
    for i,g in enumerate(GROUPS):
        vals=np.array(data['nuclei'][g]);ax.bar(i,vals.mean(),width=.9,color=BLUE[i],edgecolor='#777777',linewidth=.45)
        ax.errorbar(i,vals.mean(),yerr=vals.std(ddof=1),color='#333333',lw=.65,capsize=2,capthick=.6)
        ax.scatter(i+np.array([-.14,.02,.15]),vals,c='black',s=7*PT,zorder=4)
    ax.set_ylim(-1500,32000);ax.set_yticks([0,10000,20000,30000],['0','10,000','20,000','30,000']);ax.set_xlim(-.6,2.6)
    ax.set_xticks(range(3),GROUPS,rotation=45,ha='right');ax.tick_params(labelsize=22*PT)
    text(fig,1068,30,'Nuclei',28,ha='center')
    records=[]
    for title,box,lim,ticks in [('Genes',(1230,60,144,220),5200,[0,1000,2000,3000,4000,5000]),('UMIs',(1467,60,143,220),10500,[0,2500,5000,7500,10000])]:
        ax=axes(fig,box,'B_'+title)
        stats=[];positions=[]
        for g in range(3):
            for r in range(3):
                if title=='Genes':
                    med=[1450,1850,1800,1650,1950,2080,1900,1750,1660][g*3+r]
                    q1=med-360;q3=med+420;lo=500+50*r;hi=[3200,3650,3750,3510,4300,3900,3800,3700,3600][g*3+r]
                else:
                    med=[2400,3400,3250,2700,3990,3350,3300,3200,2950][g*3+r]
                    q1=med-780;q3=med+1400;lo=700+100*r;hi=[8200,8250,7000,7200,9800,8600,8000,7600,7550][g*3+r]
                d=dict(med=med,q1=q1,q3=q3,whislo=lo,whishi=hi,fliers=[]);stats.append(d);positions.append(g+(r-1)*.22)
                records.append(dict(metric=title,genotype=GROUPS[g],replicate=r+1,**{k:v for k,v in d.items() if k!='fliers'}))
        bp=ax.bxp(stats,positions=positions,widths=.21,showfliers=False,showcaps=False,patch_artist=True,manage_ticks=False,boxprops={'linewidth':.45,'edgecolor':'#777777'},medianprops={'color':'#555555','linewidth':.7},whiskerprops={'color':'#888888','linewidth':.45})
        for i,p in enumerate(bp['boxes']):p.set_facecolor(BLUE[i//3])
        ax.set_ylim(-lim*.025,lim);ax.set_xlim(-.6,2.6);ax.set_yticks(ticks,[f'{v:,}' if title=='UMIs' else str(v) for v in ticks]);ax.set_xticks(range(3),GROUPS,rotation=45,ha='right');ax.tick_params(labelsize=22*PT)
        text(fig,box[0]+box[2]/2,30,title,28,ha='center')
    pd.DataFrame(records).to_csv(BASE/'source_data/qc_demo_box_summary.csv',index=False)

def draw_panel_d(fig):
    text(fig,654,370,'31 clusters',23,ha='center');text(fig,638,394,'216,830 nuclei',22,ha='center')
    ax=axes(fig,(629,409,72,75),'D')
    vals=np.rint(np.array([[24500,22500,29300],[22900,23800,25900],[18300,29200,28930]]) * 216830/225330).astype(int)
    vals[-1,-1]+=216830-vals.sum()
    pd.DataFrame([(g,r+1,int(v)) for g,row in zip(GROUPS,vals) for r,v in enumerate(row)],columns=['genotype','replicate','synthetic_nuclei']).to_csv(BASE/'source_data/qc_demo_cluster_counts.csv',index=False)
    for i,row in enumerate(vals):
        left=0
        for v in row:ax.barh(2-i,v,left=left,height=.66,color=BLUE[i],edgecolor='#777777',linewidth=.45);left+=v
        text(fig,704,420+i*25,'n=3',16)
    ax.set_ylim(-.6,2.5);ax.set_xlim(0,90000);ax.set_yticks([2,1,0],GROUPS);ax.set_xticks([0,75000],['0','75k']);ax.tick_params(labelsize=16*PT,length=2)

def draw_panel_e(fig):
    text(fig,654,559,'iLISI (geno)',20,ha='center');ax=axes(fig,(585,573,127,29),'E')
    x=np.linspace(1,3,220);y=(.05+1.7/(1+np.exp(-4.5*(x-2.56))))*np.minimum(1,(3.025-x)/.035)
    ax.fill_between(x,y,color='#AAAAAA');ax.plot(x,y,color='#222222',lw=.65);ax.axvline(2.75,color='#333333',ls=(0,(2,2)),lw=.5)
    ax.set_xlim(.9,3.07);ax.set_ylim(0,1.65);ax.set_xticks([1,2,3]);ax.set_yticks([]);ax.tick_params(labelsize=18*PT,length=2)
    text(fig,567,587,'Freq',19,rotation=90,ha='center');text(fig,648,640,'score',20,ha='center')
    pd.DataFrame({'score':x,'synthetic_density':y}).to_csv(BASE/'source_data/qc_demo_ilisi.csv',index=False)

if __name__=='__main__':
    import matplotlib.pyplot as plt
    from layout import style,W,H,WIDTH_MM,HEIGHT_MM
    style();fig=plt.figure(figsize=(WIDTH_MM/25.4,HEIGHT_MM/25.4));draw_panel_b(fig);draw_panel_d(fig);draw_panel_e(fig);fig.savefig(BASE/'qc_preview.png',dpi=226);plt.close(fig)


