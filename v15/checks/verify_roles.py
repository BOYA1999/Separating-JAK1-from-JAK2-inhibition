"""Check all extremizing assignments without SciPy or integer programming.

Also bound the V14 ratio-change statistic edge by edge. These *outer*
bounds for the original statistic make no claim of simultaneous sharpness.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import chain
import csv, hashlib
from check_patents import OUT, SRC, A, B, load, save

def results(name):
    with (OUT/(name+'.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

for row in results('input_sha256'):
    assert hashlib.sha256((SRC/row['file']).read_bytes()).hexdigest()==row['sha256']

assignments=defaultdict(dict)
def key(row):
    return tuple(row[k] for k in ['publication','numerator','denominator','extreme'])

for row in results('feasible_roles'):
    i=int(row['example'])
    assert i not in assignments[key(row)]
    assignments[key(row)][i]=row['feasible_role']

outer=[]
verified=0
for src in [A,B]:
    x,y,raw,edges=load(src,'expanded')
    r={i:y[i]/x[i] for i in y}
    limit={i:F(raw[i][1:])/x[i] for i in x if raw[i].startswith('<')}
    observed=forced=possible=0
    for u,v in edges:
        if u in r and v in r:
            if r[u]>=10*r[v] or r[v]>=10*r[u]:
                observed+=1
        elif ((u in r and v in limit and r[u]>=10*limit[v])
              or (v in r and u in limit and r[v]>=10*limit[u])):
            forced+=1
        else:
            possible+=1
    outer.append(dict(publication=src,pairs=len(edges),known_events=observed,forced_by_bounds=forced,
        other_unresolved=possible,minimum_outer=observed+forced,maximum_outer=observed+forced+possible))
    for row in results('patent_bounds'):
        if row['publication']!=src: continue
        roles=assignments[key(row)]
        assert set(roles)==set(x)-set(y)
        assert all(roles[i]=='other' for i in limit)
        # Feasibility witnesses in ratio space, never estimates of missing IC50.
        z=r|{i:limit[i]/2 if i in limit else
             {'near':F(1),'preferred':F(10),'other':F(4)}[s] for i,s in roles.items()}
        start={i for i,t in z.items() if 1<3*t<9}
        preferred={i for i,t in z.items() if t>=10}
        eligible={(u,v) for u,v in edges if start.intersection((u,v))}
        comparisons=defaultdict(list)
        for u,v in eligible:
            if u in start and v in preferred: comparisons[v].append(x[u]/x[v])
            if v in start and u in preferred: comparisons[u].append(x[v]/x[u])
        groups=[ratios for ratios in comparisons.values() if len(ratios)>1]
        ratios=list(chain.from_iterable(comparisons.values()))
        counts=dict(eligible=len(eligible),preferred=len(ratios),retained=sum(q>=1 for q in ratios),
                     lost=sum(q<1 for q in ratios),lost030=sum(1000*q**10<=1 for q in ratios),
                     multi=len(groups),switch=sum(min(g)<1<=max(g) for g in groups),
                     switch030=sum(1000*min(g)**10<=1 and max(g)**10>=1000 for g in groups))
        assert int(row['n'])==counts[row['numerator']]
        assert int(row['d'])==counts[row['denominator']]
        assert abs(float(row['fraction'])-int(row['n'])/int(row['d']))<1e-12
        verified+=1
assert verified==24
save('ratio_change_outer',outer)
print('Verified',verified,'feasible endpoints, source hashes and all role assignments.')
print(outer)
