"""Independent endpoint calculations and source omission checks using concentrations rather than p values."""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
import pandas as pd, math,os
root=Path(__file__).resolve().parent
os.chdir(root)
d=root/'external'
ent=pd.read_csv(d/'entities.csv')
g=pd.read_csv(d/'graph.csv')
v=pd.read_csv(d/'summary.csv')
b=pd.read_csv(d/'bdb.csv.gz',dtype=str)
assert len(b)==38104
def table(n):
    rows=b[b.patent==n].pivot(index='monomer',columns='entry',values='ic50')
    return sorted(map(tuple,rows.astype(float).to_numpy()))
assert table('US11919896')==table('US12419873')
for name,block in ent[ent.tier!='prior'].groupby('patent'):
    data=b.set_index('rsid')
    for r in block.itertuples():
        for key,target,unit in [(r.rsid1,'JAK1_HUMAN',r.v1),(r.rsid2,'JAK2_HUMAN',r.v2)]:
            s=data.loc[str(int(key))]
            assert s.entry==target and s.ik[:14]==r.connect and float(s.ic50)==unit and str(r.id)=='M'+s.monomer
seen=set()
for r in g.itertuples():
    t=tuple(sorted([r.i,r.j]))
    assert t not in seen
    seen.add(t)
def recalc(t,w=10):
    p={r.id:(F(str(r.v1)),F(str(r.v2))) for r in t.itertuples()}
    s=Counter();parents=defaultdict(list);targets=defaultdict(list)
    for x,y in seen:
        if x not in p or y not in p:continue
        a,b=p[x];c,d=p[y]
        r=b/a;u=d/c
        s['pairs']+=1
        s['ratio10']+=max(u/r,r/u)>=10
        eligible=False
        for i,j,initial,final,relative in [(x,y,r,u,a/c),(y,x,u,r,c/a)]:
            if not F(1,3)<initial<3:continue
            s['directions']+=1; eligible=True
            parents[i].append(int(final>=w and relative>=1))
            if final>=w:
                targets[j].append(float(relative))
                s['preferred']+=1
                s['joint']+=relative>=1
                s['lost']+=relative<1
                s['loss30']+=float(relative)<=10**(-0.3)
                s['loss50']+=float(relative)<=10**(-0.5)
        s['eligible']+=int(eligible)
    s['starts']=len(parents)
    s['partners']=len(targets)
    s['equal_start']=sum(sum(v)/len(v) for v in parents.values())/len(parents) if parents else math.nan
    for t in targets.values():
        s['multi']+=len(t)>1
        s['switch']+=min(t)<1<=max(t)
        s['strong']+=min(t)<=10**(-.3) and max(t)>=10**.3
    return {k:s[k] for k in 'pairs ratio10 eligible directions starts preferred partners lost loss30 loss50 joint equal_start multi switch strong'.split()}
variants=[];checked=0
for mode in v['mode'].unique():
    raw=ent.dropna(subset=['v1','v2']).sort_values('example')
    t=raw if mode=='all_examples' else raw.drop_duplicates('connect',keep={'last':'last','unique_only':False}.get(mode,'first'))
    if mode=='below_10000':t=t[(t.v1<1e4)&(t.v2<1e4)]
    if mode=='new_scaffold':t=t[~t.old_scaffold]
    for r in v[v['mode']==mode].itertuples():
        k=t[t.patent==r.source] if r.source!='TOTAL' else t if r.tier=='all_sources' else t[t.tier!='mixed'] if r.tier=='clean_both' else t[t.tier==r.tier]
        yy=recalc(k)
        checked+=1
        for n,y in yy.items():
            assert (pd.isna(y) and pd.isna(getattr(r,n))) or abs(getattr(r,n)-y)<1e-10,(mode,r.source,n,getattr(r,n),y)
    if mode=='first':
        clean=t[t.tier!='mixed']
        for label,sub in [('prior',t[t.tier=='prior']),('new_clean',t[t.tier=='new_clean']),('clean_both',clean)]:
            for w in [10,11,12,15,20,25]:
                variants.append(dict(tier=label,window=w,omitted='none',**recalc(sub,w)))
        for pat in clean.patent.unique():
            variants.append(dict(tier='clean_both',window=10,omitted=pat,**recalc(clean[clean.patent!=pat])))
pd.DataFrame(variants).to_csv(d/'sensitivity.csv',index=False)
print('OK',checked,'summaries checked against rational arithmetic. Matched both duplicate patent concentration tables and every retained BindingDB monomer to raw records.')
