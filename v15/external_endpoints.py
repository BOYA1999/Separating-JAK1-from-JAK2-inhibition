"""Evaluate the V14 estimands on all exact, same-source biochemical JAK1/JAK2 comparisons."""
from pathlib import Path
import numpy as np,pandas as pd
from decimal import Decimal as D
import math
out=Path(__file__).resolve().parent/'external'
e=pd.read_csv(out/'entities.csv').dropna(subset=['v1','v2']).sort_values(['patent','example'])
g=pd.read_csv(out/'graph.csv')
summ=[];dirs=[];comps=[];pairlist=[]
def evaluate(z,title,tier,mode):
    h=z.set_index('id')
    p=g[g.i.isin(h.index)&g.j.isin(h.index)].copy()
    f=[]
    for r in p.itertuples():
        i,j=r.i,r.j
        a,b,c,d=[D(str(y)) for y in (h.at[i,'v1'],h.at[i,'v2'],h.at[j,'v1'],h.at[j,'v2'])]
        ai=3*b>a and b<3*a
        aj=3*d>c and d<3*c
        ratio=max(b*c,d*a)>=10*min(b*c,d*a)
        if mode=='first' and title!='TOTAL':
            pairlist.append([r.patent,i,j,a,b,c,d,ai,aj,ratio])
        for x,y,v,w,s,t,ok in [(i,j,a,b,c,d,ai),(j,i,c,d,a,b,aj)]:
            if not ok:continue
            dp=math.log10(float(v/s))
            f.append([r.patent,x,y,float(v),float(w),float(s),float(t),float(t/s),dp,ratio,t>=10*s,v>=s,dp<=-.30,dp<=-.50,dp>=.30,t>w])
    col='patent start partner start_1 start_2 partner_1 partner_2 window delta_p ratio10 preferred retained loss30 loss50 gain30 weaker_2'.split()
    q=pd.DataFrame(f,columns=col)
    if mode=='first' and title!='TOTAL':dirs.append(q)
    q['joint']=q.preferred & q.retained
    l=q[q.preferred.astype(bool)]
    c=l.groupby(['patent','partner']).agg(starts=('start','nunique'),min_dp=('delta_p','min'),max_dp=('delta_p','max')).reset_index()
    c=c[c.starts>=2].copy()
    c['switch']=(c.min_dp<0)&(c.max_dp>=0)
    c['strong']=(c.min_dp<=-.30)&(c.max_dp>=.30)
    if mode=='first' and title!='TOTAL':comps.append(c)
    eligible=q.apply(lambda r:'|'.join(sorted((r.start,r.partner))),axis=1).nunique() if len(q) else 0
    a=q.groupby('start').joint.mean()
    assert len(l)==q.joint.sum()+sum(l.retained==False)
    if len(p):
        sil=h.v2/h.v1
        s=np.log10(p.i.map(sil)/p.j.map(sil))
        nchange=int((np.abs(s)>=1-1e-10).sum())
    else:nchange=0
    summ.append(dict(mode=mode,tier=tier,source=title,complete_connectivities=z.connect.nunique(),n_entities=len(h),paired=len(set(p.i)|set(p.j)),pairs=len(p),ratio10=nchange,eligible=eligible,directions=len(q),starts=len(a),preferred=len(l),partners=l.partner.nunique(),lost=len(l)-int(q.joint.sum()),loss30=int(l.loss30.sum()),loss50=int(l.loss50.sum()),joint=int(q.joint.sum()),weaker2=int((l.weaker_2&l.retained).sum()),equal_start=a.mean(),multi=len(c),switch=int(c.switch.sum()),strong=int(c.strong.sum())))
for mode in ['first','last','unique_only','new_scaffold','below_10000','all_examples']:
    if mode=='all_examples': z=e
    else:z=e.drop_duplicates('connect',keep=False if mode=='unique_only' else 'last' if mode=='last' else 'first')
    if mode=='new_scaffold':z=z[~z.old_scaffold]
    if mode=='below_10000':z=z[(z.v1<10000)&(z.v2<10000)]
    for name,k in e.groupby('patent'):
        evaluate(z[z.patent==name],name,k.tier.iloc[0],mode)
    for tier in ['prior','new_clean','mixed','clean_both','all_sources']:
        tiers={'clean_both':['prior','new_clean'],'all_sources':['prior','new_clean','mixed']}.get(tier,[tier])
        evaluate(z[z.tier.isin(tiers)],'TOTAL',tier,mode)
v=pd.DataFrame(summ)
v.to_csv(out/'summary.csv',index=False)
q=pd.concat([x for x in dirs if len(x)],ignore_index=True)
q.to_csv(out/'directions.csv',index=False)
q[q.preferred.astype(bool)].to_csv(out/'preferred.csv',index=False)
pd.concat([x for x in comps if len(x)],ignore_index=True).to_csv(out/'comparators.csv',index=False)
p=pd.DataFrame(pairlist,columns='source i j i1 i2 j1 j2 near_i near_j ratio10'.split())
p.to_csv(out/'all_pairs.csv',index=False)
assert p.ratio10.sum()==v.query("source=='TOTAL' and mode=='first' and tier=='all_sources'").ratio10.iloc[0]
print(v.query("mode=='first' or (tier=='clean_both' and source=='TOTAL')").to_string(index=False))
