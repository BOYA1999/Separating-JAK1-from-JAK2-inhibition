"""Independent reconstruction: compose sets and use Decimal medians, without calling analyse.py."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,json,statistics,math
from decimal import Decimal as D
import pandas as pd
from extract import BASE,SRC,SYSTEMS
RES=BASE/'results'
def rows(file):
 with file.open(encoding='utf-8-sig',newline='') as f:
  yield from csv.DictReader(f)
def mmpkeys():
 with gzip.open(SRC/'dual.csv.gz','rt',encoding='ascii') as f:
  return sorted(set(tuple(sorted((q[2],q[3]))) for q in csv.reader(f,delimiter='\t',quoting=csv.QUOTE_NONE)))
def assess():
 d=pd.read_parquet(SRC/'records.parquet')
 jak=d.loc[d.target.isin(['JAK1','JAK2','JAK3','TYK2'])]
 known=set(jak.cid)
 conn=set(jak.inchikey.dropna().str[:14])
 docs=set(jak.doc)
 control_exclude={int(k['activity_id']) for k in rows(SRC/'additional_JAK2_Ki.csv')}
 approved={(k['compound_id'],t,D(k[t+'_nM'])) for k in rows(SRC/'US9346810B2_exact.csv') for t in ['JAK1','JAK2','JAK3']}
 mmps=mmpkeys()
 selected=pd.read_parquet(RES/'first_pairs.parquet')
 master={(u.system,u.id1,u.id2):(u.doc,u.tickA1,u.tickB1,u.tickA2,u.tickB2) for u in selected.itertuples()}
 assert len(master)==len(selected)
 check={(row['scenario'],row['intended']):row for row in rows(RES/'systems_sensitivity.csv')}
 r=[]
 examples=[]
 for system,(a,b) in SYSTEMS.items():
  ts=[a,b]+(['JAK3','TYK2'] if system=='JAK' else [])
  raw=[x for x in d[d.target.isin(ts)].itertuples() if x.activity_id not in control_exclude]
  levels=defaultdict(list)
  for x in raw:levels[x.doc].append(D(x.standard_value))
  omit={doc for doc,v in levels.items() if len(v)>=30 and len(set(v))<=12}
  for mode in (['first'] if system=='JAK' else ['first','publication_direct_noJAK_nM']):
   precise=mode!='first'
   vals=defaultdict(list)
   for x in raw:
    if x.target not in [a,b] or x.assay_type!='B' or x.standard_type!='IC50' or x.doc in omit:continue
    if system=='JAK' and x.doc=='CHEMBL3886703' and (x.cid,x.target,D(x.standard_value)) not in approved:continue
    if precise:
     if x.doc_type!='PUBLICATION' or x.assay_organism!='Homo sapiens' or x.confidence_score!=9 or not pd.isna(x.variant_id) or not pd.isna(x.data_validity_comment):continue
     if x.doc in docs or x.cid in known or not x.inchikey or x.inchikey[:14] in conn:continue
    vals[x.doc,x.cid,x.target].append(x)
   sets=defaultdict(set)
   med={}
   assay={}
   for (doc,cid,t),v in vals.items():
    if t==a and (doc,cid,b) in vals:sets[cid].add(doc)
    assay[doc,cid,t]=set(x.assay for x in v)
    if precise:
     med[doc,cid,t]=statistics.median(D(x.standard_value).log10() for x in v)
    else:med[doc,cid,t]=statistics.median(-D(x.pchembl_value) for x in v)
   pairs=[]
   for i,j in mmps:
    if i not in sets or j not in sets:continue
    for doc in sorted(sets[i]&sets[j]):
     if precise and any(len(assay[doc,i,t]|assay[doc,j,t])!=1 for t in (a,b)):continue
     z=tuple(med[doc,c,t] for c in (i,j) for t in (a,b))
     if not precise:assert master.pop((system,i,j))==(doc,)+tuple(-v*200 for v in z)
     pairs.append((doc,i,j))
     break
   for t,c in [(a,b),(b,a)]:
    cnt=Counter()
    parents=defaultdict(list)
    partners=defaultdict(dict)
    for doc,i,j in pairs:
     z={x:med[doc,x,c]-med[doc,x,t] for x in (i,j)}
     cnt['pairs']+=1
     cnt['ratio10']+=int(abs(z[i]-z[j])>=D(1)-D('1e-24'))
     near=[x for x in (i,j) if abs(z[x])<D(3).log10()-D('1e-24')]
     cnt['eligible']+=bool(near)
     cnt['both_near']+=len(near)==2
     for x in near:
      y=j if x==i else i
      cnt['directed']+=1
      good=z[y]>=D(1)-D('1e-24')
      delta=med[doc,x,t]-med[doc,y,t]
      parents[x].append(int(good and delta>=0))
      if good:
       cnt['preferred']+=1
       cnt['losses']+=delta<0
       cnt['losses30']+=delta<=D('-0.30')
       cnt['losses50']+=delta<=D('-0.50')
       cnt['joint']+=delta>=0
       partners[doc,y][x]=delta
    cnt['starts']=len(parents)
    cnt['favourable_starts']=sum(bool(sum(q)) for q in parents.values())
    for (doc,y),deltas in sorted(partners.items()):
     if len(deltas)<2:continue
     cnt['multi']+=1
     lo,hi=min(deltas.values()),max(deltas.values())
     cnt['switches']+=lo<0<=hi
     strong=lo<=D('-0.30') and hi>=D('0.30')
     cnt['strong_switches']+=strong
     if strong and precise:
      # Keep all strong switches. For each show the greatest gain and loss, with ID ties resolved lexically.
      out=dict(system=system,intended=t,counter=c,document=doc,doi=vals[doc,y,t][0].doi,assay_intended=next(iter(assay[doc,y,t])),assay_counter=next(iter(assay[doc,y,c])))
      for label,cid in [('partner',y),('gain_start',min(x for x in deltas if deltas[x]==hi)),('loss_start',min(x for x in deltas if deltas[x]==lo))]:
       out[label]=cid
       for dest,bio in [('intended',t),('counter',c)]:
        out[label+'_'+dest+'_nM']=float(10**med[doc,cid,bio])
        out[label+'_'+dest+'_activities']='|'.join(str(x.activity_id) for x in vals[doc,cid,bio])
      out['gain_log']=float(hi);out['loss_log']=float(lo)
      examples.append(out)
    ref=check[mode,t]
    for k in ['pairs','ratio10','eligible','both_near','directed','starts','favourable_starts','preferred','losses','losses30','losses50','joint','multi','switches','strong_switches']:
     assert int(ref[k])==cnt[k],(mode,system,t,k,ref[k],cnt[k])
    if len(parents):assert abs(statistics.mean(statistics.mean(u) for u in parents.values())-float(ref['equal_start_fraction']))<1e-9
    r.append(dict(system=system,intended=t,scenario=mode,checked='15 counts plus equal-start mean'))
    print('checked',system,t,mode,flush=True)
 assert not master
 pd.DataFrame(examples).to_csv(RES/'strong_examples_strict.csv',index=False,float_format='%.12g')
 y=selected[~selected.system.eq('JAK')]
 status=dict(checked=r,unique_keys=len(mmps),control_and_external_pair_records=len(selected),external_pairs_by_system=len(y),external_unique_ids=len(set(y.id1)|set(y.id2)),external_unique_pairs=len(y.drop_duplicates(['id1','id2'])),external_docs=y.doc.nunique(),strong_examples_strict=len(examples),status='PASS')
 (RES/'verification.json').write_text(json.dumps(status,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':assess()
