"""Local replication of V14 in the two previously transcribed external series.

Threshold comparisons use rational arithmetic, with no log rounding. SciPy
is needed only for the partial-identification exercise. No network access.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import chain
from statistics import median, mean
import csv, hashlib, sys

OUT = Path(__file__).resolve().parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT.parent / 'external' / 'patent_inputs'
A, B = 'US20110294826A1', 'US20240083881A1'
inputs = {}

def read(name):
    p = SRC / name
    inputs[name] = hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def save(name, rows):
    with (OUT / (name + '.csv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def exact(v):
    return v not in {'NA', ''} and not v.startswith(('<', '>'))

def load(src, mode):
    """Complete first occurrence per graph, with optional supplementary graphs."""
    ids = {int(z['example']): z['connectivity'] for z in read('overlap.csv')
           if z['publication'] == src and z['v14_ids'] == '' and z['cross_family'] == 'False'}
    d = read(src + ('_assay.csv' if src == A else '_T4.csv'))
    suffix = '_uM' if src == A else '_nM'
    scale = 1000 if src == A else 1
    assert len(ids) == len(d) == (57 if src == A else 232)
    count = Counter(ids.values())
    x, y, graphs, raw_y = {}, {}, set(), {}
    for supp in ([False, True] if mode == 'expanded' else [False]):
        for z in sorted(d, key=lambda z: int(z['example']), reverse=(mode == 'last')):
            i = int(z['example'])
            a, b = z['JAK1'+suffix], z['JAK2'+suffix]
            if not exact(a) or exact(b) == supp:
                continue
            if mode == 'unique' and count[ids[i]] > 1:
                continue
            if mode != 'all' and ids[i] in graphs:
                continue
            graphs.add(ids[i])
            x[i] = F(a)*scale
            raw_y[i] = b
            if not supp:
                y[i] = F(b)*scale
            else:
                # In these panels all retained one-sided values are JAK2 upper
                # bounds so small that neither start nor preferred is possible.
                assert b in {'NA', ''} or (b[0]=='<' and 3*F(b[1:])*scale <= x[i])
    e = [(int(z['example1']), int(z['example2'])) for z in read('pairs.csv')
         if z['publication']==src and int(z['example1']) in x and int(z['example2']) in x]
    assert len(set(e)) == len(e) and all(a<b and ids[a]!=ids[b] for a,b in e)
    return x, y, raw_y, e

def strong(a,b):
    return a**10 >= 1000 * b**10

def calc(src, mode):
    x,y,_,edges = load(src, mode)
    near = {i for i in x if 3*y[i]>x[i] and y[i]<3*x[i]}
    ratio = {i:y[i]/x[i] for i in x}
    pref = {i for i in x if ratio[i]>=10}
    eligible = [(a,b) for a,b in edges if a in near or b in near]
    dirs = [(a,b) for u,v in eligible for a,b in [(u,v),(v,u)] if a in near]
    hits = [(a,b) for a,b in dirs if b in pref]
    kept = [(a,b) for a,b in hits if x[b]<=x[a]]
    parents = Counter(a for a,b in dirs)
    retained = Counter(a for a,b in kept)
    partner = defaultdict(list)
    for a,b in hits:
        partner[b].append(a)
    multi = {b:g for b,g in partner.items() if len(g)>=2}
    switches = {b for b,g in multi.items() if min(x[a] for a in g)<x[b]<=max(x[a] for a in g)}
    robust = {b for b,g in multi.items() if strong(x[b],min(x[a] for a in g))
              and strong(max(x[a] for a in g),x[b])}
    if mode == 'first':
        for a,b in sorted(hits,key=lambda ab: (ab[1],ab[0])):
            hit_rows.append(dict(publication=src, start=a, partner=b,
                start_JAK1_nM=float(x[a]),start_JAK2_nM=float(y[a]),partner_JAK1_nM=float(x[b]),
                partner_JAK2_nM=float(y[b]),window=float(ratio[b]),retained=x[b]<=x[a],
                lost_030=strong(x[b],x[a]),gained_030=strong(x[a],x[b]),
                partner_starts=len(partner[b]),switch=b in switches,switch_030=b in robust))
    return dict(publication=src,representation=mode,structures=len(x),in_pairs=len(set(chain.from_iterable(edges))),
        pairs=len(edges),ratio10_change=sum(max(ratio[a],ratio[b])>=10*min(ratio[a],ratio[b]) for a,b in edges),
        eligible=len(eligible),directions=len(dirs),starts=len(parents),preferred=len(hits),retained=len(kept),
        lost=len(hits)-len(kept),lost030=sum(strong(x[b],x[a]) for a,b in hits),
        lost050=sum(x[b]**2>=10*x[a]**2 for a,b in hits),gain030=sum(strong(x[a],x[b]) for a,b in hits),
        retained_weaker_JAK2=sum(y[b]>y[a] for a,b in kept),parents_with_hit=len(retained),
        parent_mean=mean(retained[a]/parents[a] for a in parents),parent_median=median(retained[a]/parents[a] for a in parents),
        unique_preferred=len(partner),multi_start=len(multi),switch=len(switches),switch030=len(robust))


class Logic:
    """Binary gates with simplification of known constants. Index 0 holds 1."""
    def __init__(self):
        self.n=1
        self.rows=[]
        self.cache={}
    def var(self):
        self.n+=1
        return self.n-1
    def row(self,terms,lo,hi):
        co=Counter()
        for i,weight in terms:
            if type(i)==bool:
                co[0]+=weight*int(i)
            else:
                co[i]+=weight
        self.rows.append((co,lo,hi))
    def gate(self,vals,k):
        k-=sum(v is True for v in vals)
        vv=tuple(sorted(v for v in vals if type(v)!=bool))
        if k<=0: return True
        if k>len(vv): return False
        if len(vv)==1: return vv[0]
        key=(vv,k)
        if key not in self.cache:
            u=self.var()
            self.cache[key]=u
            self.row([(v,1) for v in vv]+[(u,-k)],0,len(vv))
            self.row([(v,1) for v in vv]+[(u,-len(vv)+k-1)],-len(vv),k-1)
        return self.cache[key]
    def solve(self, expressions,metrics):
        import numpy as np
        from scipy.sparse import coo_matrix
        from scipy.optimize import milp,LinearConstraint,Bounds
        def vec(g):
            a=np.zeros(self.n)
            for v in g:
                if type(v)==bool: a[0]+=int(v)
                else: a[v]+=1
            return a
        cols={k:vec(v) for k,v in expressions.items()}
        self.row([(0,1)],1,1)
        ii,jj,xx=zip(*[(i,j,w) for i,(row,low,high) in enumerate(self.rows) for j,w in row.items()])
        mat=coo_matrix((xx,(ii,jj)),shape=(len(self.rows),self.n)).tocsc()
        lo,hi=zip(*[(low,high) for _,low,high in self.rows])
        con=LinearConstraint(mat,lo,hi)
        for num,den in metrics:
            for sense,sign in [('min',1),('max',-1)]:
                f=F(0)
                for _ in range(100):
                    # Integer-scaled Dinkelbach subproblem, solved to zero gap.
                    obj=sign*(f.denominator*cols[num]-f.numerator*cols[den])
                    r=milp(obj,integrality=1,bounds=Bounds(0,1),constraints=con,
                           options={'mip_rel_gap':0.0,'time_limit':180})
                    assert r.success,r.message
                    v=np.rint(r.x).astype(int)
                    assert np.all(mat@v>=lo) and np.all(mat@v<=hi)
                    n,d=int(v@cols[num]),int(v@cols[den])
                    assert d>0
                    if f==F(n,d): break
                    f=F(n,d)
                else: raise RuntimeError("No ratio convergence")
                yield num,den,sense,n,d,v


def sensitivity(src):
    x,y,raw,e=load(src,'expanded')
    G=Logic()
    start,pref={},{}
    for i in sorted(x):
        if i in y:
            start[i]=3*y[i]>x[i] and y[i]<3*x[i]
            pref[i]=y[i]>=10*x[i]
        elif raw[i].startswith('<'):
            start[i]=pref[i]=False
        else:
            start[i],pref[i]=G.var(),G.var()
            G.row([(start[i],1),(pref[i],1)],0,1)
    counts=defaultdict(list)
    partners=defaultdict(list)
    for a,b in e:
        counts['eligible'].append(G.gate([start[a],start[b]],1))
        for u,v in ((a,b),(b,a)):
            h=G.gate([start[u],pref[v]],2)
            counts['preferred'].append(h)
            counts['retained' if x[v]<=x[u] else 'lost'].append(h)
            if strong(x[v],x[u]): counts['lost030'].append(h)
            partners[v].append((u,h))
    for b,z in partners.items():
        counts['multi'].append(G.gate([h for a,h in z],2))
        counts['switch'].append(G.gate([G.gate([h for a,h in z if x[b]<=x[a]],1),
                                        G.gate([h for a,h in z if x[b]>x[a]],1)],2))
        counts['switch030'].append(G.gate([G.gate([h for a,h in z if strong(x[a],x[b])],1),
                                           G.gate([h for a,h in z if strong(x[b],x[a])],1)],2))
    def inspect(v):
        # Recheck every extremum without the optimization gates.
        s={i for i,k in start.items() if (k if type(k)==bool else v[k])}
        p={i for i,k in pref.items() if (k if type(k)==bool else v[k])}
        assert not s.intersection(p)
        d=Counter()
        matches=defaultdict(list)
        for a,b in e:
            d['eligible']+=int(a in s or b in s)
            if b in s: a,b=b,a
            if a in s and b in p:
                d['preferred']+=1
                d['retained']+=int(x[b]<=x[a])
                d['lost']+=int(x[b]>x[a])
                d['lost030']+=int(strong(x[b],x[a]))
                matches[b].append(x[a])
        for b,t in matches.items():
            d['multi']+=int(len(t)>=2)
            d['switch']+=int(min(t)<x[b]<=max(t))
            d['switch030']+=int(strong(x[b],min(t)) and strong(max(t),x[b]))
        return s,p,d
    metrics=[('retained','eligible'),('preferred','eligible'),('lost','preferred'),
             ('lost030','preferred'),('switch','multi'),('switch030','multi')]
    for num,den,direction,n,d,v in G.solve(counts,metrics):
        s,p,check=inspect(v)
        assert check[num]==n and check[den]==d
        result=dict(publication=src,n_JAK1=len(x),n_complete=len(y),
            n_upper=sum(z.startswith('<') for z in raw.values()),n_missing=sum(z in {'','NA'} for z in raw.values()),
            pairs=len(e),numerator=num,denominator=den,extreme=direction,n=n,d=d,fraction=n/d)
        print(src,num,den,direction,n,d,n/d,flush=True)
        bounds.append(result)
        for i in sorted(set(x)-set(y)):
            witness.append(dict(publication=src,numerator=num,denominator=den,extreme=direction,example=i,
                JAK1_nM=float(x[i]),JAK2_report=raw[i],feasible_role='near' if i in s else 'preferred' if i in p else 'other'))


if __name__=='__main__':
    hit_rows,bounds,witness=[],[],[]
    complete=[calc(src,m) for src in (A,B) for m in ('first','last','unique','all')]
    save('patent_exact',complete)
    save('patent_preferred',hit_rows)
    for src in (A,B):
        print(next(t for t in complete if t['publication']==src),flush=True)
        sensitivity(src)
    save('patent_bounds',bounds)
    save('feasible_roles',witness)
    save('input_sha256',[{'file':k,'sha256':v} for k,v in inputs.items()])
