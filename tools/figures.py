"""Rebuild paper graphics and tabular checks from the supplied panel, or pass a new panel path as argument 1 and an output directory as argument 2."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from itertools import product
root=Path(__file__).resolve().parent
out=Path(sys.argv[2]) if len(sys.argv)>2 else root.parent/'paper-figures'
out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(sys.argv[1] if len(sys.argv)>1 else root.parent/'data'/'DIAGNOSTICS_FIGURES_T100.csv')
def key(seed=123,rate=35,a='proposed',sc='commune'):
    return f'seed{seed}_{sc}_lambda{rate:02d}_{a}_best'
seeds=[123,456]; rates=[20,35,70]; anchors=['proposed','previous']
scenarios=['unconstrained','national','commune','risk_class']
ids=[key(*i) for i in product(seeds,rates,anchors)]+[key(s,sc=c) for s,c in product(seeds,scenarios) if c!='commune']
ix=['id','period','insurer','risk_class']
assert not d.duplicated(ix).any() and len(d)==18*101*9
assert set(d.id)==set(ids) and set(d.period)==set(range(101)) and set(d.insurer)==set('ABC') and set(d.risk_class)==set(range(3))
assert np.isfinite(d[['quote','share','composition','loss_ratio','book_profit']]).all().all()
for v,k in [('share','insurer'),('composition','risk_class')]:
    err=(d.groupby([f for f in ix if f!=k])[v].sum()-1).abs().max()
    print(v,err)
    assert err<1e-10 and d[v].between(0,1).all()
d['centered']=d.book_profit-d.composition*d.groupby(ix[:3]).book_profit.transform('sum')
assert d.groupby(ix[:3]).centered.sum().abs().max()<1e-8
d[ix+['centered']].sort_values(ix).to_csv(out/'centered_paths.csv',index=False)
df=d.set_index(ix).sort_index()
def path(i,v='share',ins='C',r=2):return df.loc[(i,slice(None),ins,r),v].to_numpy()
rows=[]
for i in ids:
    z=df.loc[(i,100,'C')]
    s,rest=i.split('_',1);sc,lam,an,_=rest.rsplit('_',3)
    rows.append([int(s[4:]),sc,int(lam[6:])/100,an,100*z.share[2],z.quote[2]-z.quote[0],z.book_profit.sum(),z.centered[2]])
res=pd.DataFrame(rows,columns=['seed','scenario','lambda','anchor','share_high_pct','gap','profit_C','centered_C_high'])
res.to_csv(out/'endpoints.csv',index=False)
print(res.round(6).to_string(index=False))
for seed,l in product(seeds,rates):
    p,q=[path(key(seed,l,a)) for a in anchors]
    print(seed,l,'first share divergence >1e-7',np.flatnonzero(abs(p-q)>1e-7)[0], 'pp',100*(q[-1]-p[-1]))
print(df.loc[(key(),slice(None),'C',2),'centered'].to_numpy()[[0,31,32,50,100]])
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#91a2b2','axes.linewidth':.6,'axes.axisbelow':True,'axes.titleweight':'bold','text.color':'#142f43','xtick.color':'#324a60','ytick.color':'#324a60','xtick.major.size':2,'ytick.major.size':2,'legend.frameon':False,'pdf.fonttype':42})
risk=['#14816c','#dba535','#b84042']; firms=['#485367','#1574ac','#be413a']
ac=['#1766a1','#ba4a27'];ratesc=['#16826f','#294d93','#bf5024']
rl=['Low','Moderate','High']
def save(f,n):
    f.savefig(out/(n+'.png'),dpi=360,facecolor='white')
    plt.close(f)
for k,(metric,file,yl) in enumerate(zip(['quote','share','composition','loss_ratio'],['premium-facets-all-insurers','market-share-facets','portfolio-composition-facets','loss-ratio-facets'],['Current quote / initial pooled quote','Market share (%)','Share of insurer’s book (%)','Expected book loss ratio'])):
    f,axs=plt.subplots(3,4,sharex=True,sharey=True,figsize=(9.2,6.1))
    f.subplots_adjust(left=.096,right=.922,top=.855,bottom=.115,hspace=.18,wspace=.14)
    names=[f'Insurer {i}' for i in 'ABC']
    cat=names if k%2 else rl
    colors=firms if k%2 else risk
    labels=[s+' risk' for s in rl] if k%2 else names
    for r,c in product(range(3),range(4)):
        ax=axs[r,c]; i=key(sc=scenarios[c]);ax.grid(axis='y',color='#dfe6ec',lw=.55)
        if not r:ax.set_title(['No constraint','National','Commune','Risk class'][c],size=11,pad=7)
        if c==3:ax.text(1.06,.5,labels[r],rotation=-90,ha='left',va='center',transform=ax.transAxes,weight='bold')
        bot=np.zeros(4)
        for j in range(3):
            y=path(i,metric,'ABC'[j if k%2 else r],r if k%2 else j)
            if k==2:
                h=y[[0,32,50,100]]*100
                ax.bar(range(4),h,bottom=bot,width=.75,color=colors[j]);bot+=h
                ax.set_xticks(range(4),['0','32','50','100'])
            else:
                if k==0:y=y/y[0]
                if k==1:y=y*100
                ax.plot(y,color=colors[j],lw=1.65,ls=['-','--','-.'][j],zorder=4-j)
                ax.set(xlim=(0,100),xticks=[0,50,100])
        if k!=2:ax.axhline(100/3 if k==1 else 1,ls=':',color='#555e67',lw=.9,zorder=1)
        if k==1:ax.set(ylim=(0,62),yticks=[0,20,40,60])
        if k==2:ax.set(ylim=(0,100),yticks=[0,50,100])
    f.legend(handles=[Patch(color=col,label=label) if k==2 else Line2D([],[],color=col,ls=style,lw=2,label=label) for col,label,style in zip(colors,cat,['-','--','-.'])],ncol=3,loc='upper center',bbox_to_anchor=(.5,1),fontsize=11)
    f.supylabel(yl,x=.006,fontsize=11);f.supxlabel('Iteration',y=.015,fontsize=11)
    save(f,file)
for m,n,lab in [('gap','premium-gap','Quote gap (normalized units)'),('share_high_pct','market-shares','Share of high-risk households (%)'),('profit_C','profits','Book profit (normalized units)')]:
    line=m=='share_high_pct'
    f,axs=plt.subplots(2,2,sharey=True,figsize=(8.7,6.3))
    f.subplots_adjust(left=.125,right=.972,top=.84,bottom=.09,hspace=.42,wspace=.12)
    for j,ax in enumerate(axs.flat):
        ax.grid(axis='y',color='#dfe6ec',lw=.65)
        ax.set_title(['(a)  Seed 123, proposed anchor','(b)  λ = 0.20','(c)  λ = 0.35','(d)  λ = 0.70'][j],size=12,pad=7)
        if line:
            ax.set(xlim=(0,100),ylim=(0,36),xticks=[0,25,50,75,100],yticks=[0,10,20,30],xlabel='Iteration')
            if not j:
                for l,col in zip(rates,ratesc):ax.plot(100*path(key(123,l)),lw=1.9,color=col,label=f'λ = {l/100:.2f}')
                ax.legend(loc='upper right',fontsize=9)
            else:
                for s,a in product(seeds,anchors):
                    ax.plot(100*path(key(s,rates[j-1],a)),lw=1.85,ls='-' if a=='proposed' else '--',color=ac[seeds.index(s)])
        else:
            if not j:
                v=res.loc[[ids.index(key(123,l)) for l in rates],m]
                bars=[ax.bar(range(3),v,color='#1766a1',width=.63)]
                ax.set_xticks(range(3),['λ = 0.20','λ = 0.35','λ = 0.70'])
            else:
                bars=[]
                for b,a in enumerate(anchors):
                    v=res.loc[[ids.index(key(s,rates[j-1],a)) for s in seeds],m]
                    bars.append(ax.bar(np.arange(2)+(b-.5)*.37,v,color=ac[b],width=.35))
                ax.set_xticks(range(2),['Seed 123','Seed 456'])
            for b in bars:ax.bar_label(b,fmt='%.4f' if m=='gap' else '%.2f',fontsize=9,padding=3)
            ax.set_ylim(0,3.15 if m=='gap' else 6850)
    handles=([Line2D([],[],color=ac[seeds.index(s)],ls='-' if a=='proposed' else '--',lw=2,label=f'{s} · {a}') for s,a in product(seeds,anchors)] if line else [Patch(color=c,label=a.capitalize()) for a,c in zip(anchors,ac)])
    f.legend(handles=handles,ncol=len(handles),loc='upper center',bbox_to_anchor=(.54,.996),title='Panels (b)–(d)' if line else None,fontsize=10)
    f.supylabel(lab,fontsize=11,x=.006)
    save(f,'sensitivity-'+n)
