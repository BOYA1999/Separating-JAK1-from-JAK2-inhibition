"""Recompute non-JAK systems and the v14 positive control offline from frozen extracts."""
from pathlib import Path
import sys,hashlib,json,math
from itertools import combinations
import numpy as np
import pandas as pd
from extract import SRC,BASE,SYSTEMS
OUT=BASE/'results'
OUT.mkdir(exist_ok=True)
NAMES=['JAK1','JAK2','JAK3','TYK2']
K=['id1','id2']
L3=math.log10(3.)
def getraw():
 x=pd.read_parquet(SRC/'records.parquet')
 assert x.activity_id.is_unique and x.same_doc.eq(1).all() and x.standard_units.eq('nM').all() and x.standard_relation.eq('=').all()
 assert x.nm.between(0,1e6,inclusive='neither').all() and x.p100.between(300,1200).all() and x.standard_upper_value.isna().all()
 # All non-JAK systems use the entire local release. Restrict the positive control to the submitted ChEMBL snapshot.
 extra=pd.read_csv(SRC/'additional_JAK2_Ki.csv').activity_id
 u=x[x.activity_id.isin(extra)]
 assert len(u)==1000 and u.target.eq('JAK2').all() and u.standard_type.eq('Ki').all()
 x['in_control']=~x.activity_id.isin(extra)
 return x

def getmmps():
 p=pd.read_csv(SRC/'dual.csv.gz',sep='\t',header=None,usecols=[2,3],names=['smiles1','smiles2','id1','id2','transformation','constant'])
 assert p.id1.ne(p.id2).all()
 p[K]=np.sort(p[K].to_numpy(),axis=1)
 return p.drop_duplicates().sort_values(K).reset_index(drop=True)

def screened(d,system,full=False):
 if system=='JAK':
  d=d.loc[d.target.isin(NAMES)&(d.in_control|full)]
  assert len(d)==(53301 if full else 52301)
 else:d=d[d.target.isin(SYSTEMS[system])]
 flags=d.groupby('doc').agg(obs=('activity_id','size'),levels=('nm','nunique'),type=('doc_type','first'),doi=('doi','first'),patent=('patent_id','first'))
 flags['binned']=(flags.obs>=30)&(flags.levels<=12)
 flags['system']=system
 if system=='JAK':
  su=d[d.doc.eq('CHEMBL3886703')&d.assay_type.eq('B')&d.standard_type.eq('IC50')]
  v=pd.read_csv(SRC/'US9346810B2_exact.csv').melt(id_vars=['example','compound_id'],var_name='target',value_name='nm').rename(columns={'compound_id':'cid'})
  v.target=v.target.str.replace('_nM','',regex=False)
  su=su.merge(v[['cid','target','nm']]).sort_values('activity_id').drop_duplicates(['cid','target','nm'])
  assert len(su)==18
  d=pd.concat([d[d.doc.ne('CHEMBL3886703')],su[d.columns]],ignore_index=True)
 b=d.loc[d.target.isin(SYSTEMS[system])&d.assay_type.eq('B')&d.standard_type.eq('IC50')].copy()
 b['binned']=b.doc.map(flags.binned)
 b['lognm']=9-np.log10(b.nm)
 return b,flags.reset_index()

def overlap(b,targets):
 # v14 empirical overlap criteria applied to each two-target system.
 groups={doc:set(g[['cid','target','nm']].itertuples(index=False,name=None)) for doc,g in b.groupby('doc') if len(g)>=20}
 parent={doc:doc for doc in b.doc.unique()}
 def find(v):
  while v!=parent[v]:v=parent[v]
  return v
 links=[]
 for (d1,x),(d2,y) in combinations(groups.items(),2):
  z=x&y
  if len(z)<max(20,0.8*min(len(x),len(y))):continue
  if len({t[0] for t in z})<10 or len({t[2] for t in z})<10:continue
  if min(sum(t[1]==s for t in z) for s in targets)<5:continue
  k,v=sorted([find(d1),find(d2)])
  parent[v]=k
  links.append((d1,d2,len(z)))
 return {d:find(d) for d in parent},links

def medians(b,targets):
 g=b.groupby(['doc','cid','target'])
 wide=g.agg(tick=('p100','median'),nm_log=('lognm','median'),counts=('assay','nunique'),assay=('assay','min')).unstack('target')
 # Median pChEMBL is represented in 0.005-log ticks.
 wide=wide.dropna().copy()
 w=wide.index.to_frame(index=False)
 for suffix,target in zip(('A','B'),targets):
  w['tick'+suffix]=(wide['tick',target]*2).astype(int).to_numpy()
  w['nm_log'+suffix]=wide['nm_log',target].to_numpy()
  w['assay'+suffix]=wide['assay',target].where(wide['counts',target].eq(1)).to_numpy()
 return w

def build_pairs(b,m,targets):
 w=medians(b,targets)
 p=m[m.id1.isin(w.cid)&m.id2.isin(w.cid)].copy()
 for n in ('1','2'):
  w1=w.rename(columns={col:('id'+n if col=='cid' else col+n) for col in w if col!='doc'})
  p=p.merge(w1,on=['id'+n]+(['doc'] if n=='2' else []),how='inner')
 assert not p.duplicated(K+['doc']).any()
 p['same_assays']=p.assayA1.eq(p.assayA2)&p.assayB1.eq(p.assayB2)&p.assayA1.notna()&p.assayB1.notna()
 return p.sort_values(['doc','id1','id2']).reset_index(drop=True)

def calc(p,system,fav,mode,source_map,raw_nm=False):
 assert not p.duplicated(K).any()
 desired=SYSTEMS[system][fav]
 other=SYSTEMS[system][1-fav]
 base=dict(system=system,intended=desired,counter=other,scenario=mode)
 def arr(t):
  return p[[('nm_log' if raw_nm else 'tick')+t+str(n) for n in [1,2]]].to_numpy()
 a,b=arr('AB'[fav]),arr('BA'[fav])
 s=b-a
 eps=1e-10 if raw_nm else 0
 scale=1 if raw_nm else 200
 near=np.abs(s)<L3*scale-eps
 pref=s<=-scale+eps
 ratio=np.abs(s[:,1]-s[:,0])>=scale-eps
 i,j=np.where(near)
 partner=1-j
 dirn=pd.DataFrame(dict(start=p[K].to_numpy()[i,j],partner=p[K].to_numpy()[i,partner],doc=p.doc.to_numpy()[i],eligible_partner=pref[i,partner],ratio10=ratio[i],delta=a[i,partner]-a[i,j],other_delta=b[i,partner]-b[i,j]))
 dirn['retain']=dirn.eligible_partner&dirn.delta.ge(-eps)
 dirn['loss']=dirn.eligible_partner&dirn.delta.lt(-eps)
 dirn['loss30']=dirn.eligible_partner&dirn.delta.le(-0.30*scale+eps)
 dirn['gain30']=dirn.eligible_partner&dirn.delta.ge(0.30*scale-eps)
 dirn['loss50']=dirn.eligible_partner&dirn.delta.le(-0.50*scale+eps)
 hit=dirn[dirn.eligible_partner].copy()
 assert len(hit)==dirn.retain.sum()+dirn.loss.sum()
 starters=dirn.groupby('start').agg(measured=('partner','size'),joint=('retain','sum'))
 starters['rate']=starters.joint/starters.measured
 groups=hit.groupby(['doc','partner']).agg(starts=('start','nunique'),worst=('delta','min'),best=('delta','max'))
 mult=groups[groups.starts.gt(1)].copy()
 mult['switch']=mult.worst.lt(-eps)&mult.best.ge(-eps)
 mult['strict']=mult.worst.le(-0.30*scale+eps)&mult.best.ge(0.30*scale-eps)
 mult['block']=mult.index.get_level_values('doc').map(source_map)
 for tab in [hit,mult,starters]:
  for k,v in base.items():tab[k]=v
 hit['delta']=hit.delta/scale
 hit['other_delta']=hit.other_delta/scale
 mult['worst']=mult.worst/scale
 mult['best']=mult.best/scale
 near_n=near.any(axis=1).sum()
 starts=len(starters)
 summary=base|dict(pairs=len(p),docs=p.doc.nunique(),compounds=pd.unique(p[K].to_numpy().ravel()).size,
  ratio10=ratio.sum(),eligible=near_n,both_near=near.all(axis=1).sum(),directed=len(dirn),starts=starts,
  favourable_starts=starters.joint.gt(0).sum(),preferred=len(hit),preferred_partners=hit.partner.nunique(),joint=hit.retain.sum(),
  losses=hit.loss.sum(),losses30=hit.loss30.sum(),losses50=hit.loss50.sum(),unchanged=(hit.delta.abs()<=eps).sum(),
  gains30=hit.gain30.sum(),joint_and_ratio10=(hit.retain&hit.ratio10).sum(),joint_and_counterloss=(hit.retain&hit.other_delta.lt(-eps)).sum(),
  multi=len(mult),switches=mult.switch.sum(),strong_switches=mult.strict.sum(),
  docs_preferred=hit.doc.nunique(),docs_loss=hit[hit.loss].doc.nunique(),docs_loss30=hit[hit.loss30].doc.nunique(),
  docs_switch=mult[mult.switch].index.get_level_values('doc').nunique(),docs_strong=mult[mult.strict].index.get_level_values('doc').nunique(),
  blocks_preferred=hit.doc.map(source_map).nunique(),blocks_loss=hit[hit.loss].doc.map(source_map).nunique(),blocks_loss30=hit[hit.loss30].doc.map(source_map).nunique(),
  blocks_switch=mult[mult.switch].block.nunique(),blocks_strong=mult[mult.strict].block.nunique(),
  joint_pair_fraction=hit.retain.sum()/near_n if near_n else np.nan, joint_directed_fraction=dirn.retain.mean(),equal_start_fraction=starters.rate.mean(),
  loss_fraction=hit.loss.mean(),loss30_fraction=hit.loss30.mean(),switch_fraction=mult.switch.mean(),strict_switch_fraction=mult.strict.mean())
 assert len(dirn)==near_n+summary['both_near'] and summary['strong_switches']<=summary['switches']<=summary['multi']
 return summary,hit,mult.reset_index(),starters.reset_index()

def main():
 d,m=getraw(),getmmps()
 jak=d[d.target.isin(NAMES)]
 jakcid=set(jak.cid)
 jakconn=set(jak.inchikey.dropna().str[:14])
 jakdocs=set(jak.doc)
 cleanids=set(d.loc[~d.cid.isin(jakcid)&d.inchikey.notna()&~d.inchikey.str[:14].isin(jakconn),'cid'])
 results=[];hits=[];switches=[];starts=[];pairs=[];flags=[];omissions=[];links=[];source_stats=[]
 for system,targets in SYSTEMS.items():
  allb,docs=screened(d,system)
  b=allb[~allb.binned]
  block,edges=overlap(b,targets)
  links.extend((system,*e) for e in edges)
  docs['block']=docs.doc.map(block)
  flags.append(docs)
  pool=build_pairs(allb,m,targets)
  notbin=pool[~pool.doc.isin(docs[docs.binned].doc)].copy()
  middle=notbin.drop_duplicates(K,keep='first').copy()
  middle['system']=system
  middle['block']=middle.doc.map(block)
  middle['target_A'],middle['target_B']=targets
  middle['ratio10']=((middle.tickA2-middle.tickB2)-(middle.tickA1-middle.tickB1)).abs().ge(200)
  pairs.append(middle)
  strict=b.loc[b.confidence_score.eq(9)&b.variant_id.isna()&b.data_validity_comment.isna()]
  assert strict.assay_organism.eq('Homo sapiens').all()
  strictp=build_pairs(strict,m,targets)
  variants={'first':middle,'last':notbin.drop_duplicates(K,keep='last'),
    'including_binned':pool.drop_duplicates(K),'publication_only':notbin[notbin.doc.isin(docs[docs.type.eq('PUBLICATION')].doc)].drop_duplicates(K),
    'same_assays_direct_no_variant':strictp.loc[strictp.same_assays].drop_duplicates(K),'raw_nM':middle}
  if system!='JAK':
   variants['no_JAK_connectivity_or_doc']=notbin.loc[notbin.id1.isin(cleanids)&notbin.id2.isin(cleanids)&~notbin.doc.isin(jakdocs)].drop_duplicates(K)
   tight=strictp.loc[strictp.same_assays&strictp.doc.isin(docs.loc[docs.type.eq('PUBLICATION'),'doc'])&strictp.id1.isin(cleanids)&strictp.id2.isin(cleanids)&~strictp.doc.isin(jakdocs)].drop_duplicates(K)
   variants['publication_direct_noJAK_nM']=tight
  else:
   extra,check=screened(d,system,full=True)
   pd.testing.assert_frame_equal(b[['activity_id']].sort_values('activity_id').reset_index(drop=True),extra.loc[~extra.binned,['activity_id']].sort_values('activity_id').reset_index(drop=True))
  for fav in (0,1):
   for mode,p in variants.items():
    rec,h,t,s=calc(p,system,fav,mode,{g:block.get(g,g) for g in p.doc.unique()},raw_nm=mode.endswith('_nM'))
    results.append(rec)
    if mode!='first':continue
    print(system,rec['intended'],'pairs,eligible,preferred,loss,loss30,joint,multi,switch,strong,docs_strong:',*[rec[k] for k in ('pairs','eligible','preferred','losses','losses30','joint','multi','switches','strong_switches','docs_strong')],flush=True)
    hits.append(h);switches.append(t);starts.append(s)
    if system=='JAK' and fav==0:
     expected=dict(pairs=84751,eligible=19247,starts=1390,preferred=2409,joint=1706,losses=703,losses30=370,multi=276,switches=130)
     assert all(rec[k]==v for k,v in expected.items()),(rec,expected)
    # Source concentration and omission of the leading contributors to each endpoint, reassigning shared pairs.
    q=h.assign(block=h.doc.map(block)).groupby('block').agg(preferred=('partner','size'),joint=('retain','sum'),losses=('loss','sum'),losses30=('loss30','sum'))
    u=t.groupby('block').agg(multi=('partner','size'),switches=('switch','sum'),strong_switches=('strict','sum'))
    allc=q.join(u,how='left').fillna(0).astype(int).sort_index()
    allc['system']=system;allc['intended']=targets[fav]
    source_stats.append(allc.reset_index())
    top={}
    for metric in ['preferred','losses','joint','switches','strong_switches']:
     if rec[metric]>0:top.setdefault(allc[metric].idxmax(),[]).append(metric)
    for omit,metrics in top.items():
     ps=notbin[notbin.doc.map(block).ne(omit)].drop_duplicates(K)
     o=calc(ps,system,fav,'drop_leader',block)[0]
     omissions.append(dict(omitted_block=omit,leader_for='|'.join(metrics))|o)
 out=pd.DataFrame(results)
 records=[]
 for mode,g in out.loc[out.system.ne('JAK')].groupby('scenario',sort=False):
  rec={'scenario':mode,'systems':g.system.nunique(),'directions':len(g)}
  for k in ['pairs','eligible','ratio10']:
   rec['system_'+k]=int(g.drop_duplicates('system')[k].sum())
  for k in ['preferred','losses','losses30','multi','switches','strong_switches']:
   rec['directions_with_'+k]=int(g[k].gt(0).sum())
  records.append(rec)
 pd.DataFrame(records).to_csv(OUT/'direction_counts.csv',index=False)
 out[out.scenario.eq('first')].to_csv(OUT/'systems_summary.csv',index=False,float_format='%.10g')
 out.to_csv(OUT/'systems_sensitivity.csv',index=False,float_format='%.10g')
 pd.DataFrame(omissions).to_csv(OUT/'systems_omissions.csv',index=False,float_format='%.10g')
 pd.concat(source_stats).to_csv(OUT/'systems_contributors.csv',index=False)
 pd.DataFrame(links,columns=['system','doc1','doc2','common_triples']).to_csv(OUT/'source_links.csv',index=False)
 pd.concat(flags).to_csv(OUT/'documents.csv',index=False)
 pd.concat(pairs,ignore_index=True).to_parquet(OUT/'first_pairs.parquet',index=False,compression='zstd')
 pd.concat(hits,ignore_index=True).to_csv(OUT/'preferred.csv',index=False)
 pd.concat(switches,ignore_index=True).to_csv(OUT/'comparators.csv',index=False)
 pd.concat(starts,ignore_index=True).to_csv(OUT/'starting_compounds.csv',index=False,float_format='%.10g')

if __name__=='__main__':main()
