"""Independent loop over unordered graph edges, plus post-curation Ki sensitivity.
Runs from the frozen records, with original V14 IC50 curation. No network.
"""
import sys
sys.dont_write_bytecode=True
from rebuild_graph import load,jk,pd,R
from source_curation import curate,pooled_records,overlap_blocks,binding12
from collections import defaultdict,Counter
from statistics import median,mean
from pathlib import Path
import gzip, json, math
def outcome(p,graph,scenario):
    vals=defaultdict(list)
    for row in p.itertuples():
        if row.iso in ('JAK1','JAK2'):
            vals[row.molecule_chembl_id,row.iso].append(row.p100*2)
    level={}
    for x in {k[0] for k in vals}:
        if (x,'JAK1') in vals and (x,'JAK2') in vals:
            level[x]=tuple(int(median(vals[x,j])) for j in ('JAK1','JAK2'))
    num=eligible=events=n=0
    comparisons=loss=bigloss=loss050=0
    start=Counter()
    hit=Counter()
    cmp=defaultdict(list)
    for a,b in graph:
        if a not in level or b not in level:continue
        n+=1
        x1,x2=level[a]; y1,y2=level[b]
        if abs(x1-x2-y1+y2)>=200:events+=1
        if min(abs(x1-x2),abs(y1-y2))>95: continue
        eligible+=1
        for lead,partner in ((a,b),(b,a)):
            l1,l2=level[lead];t1,t2=level[partner]
            if abs(l1-l2)>95:continue
            start[lead]+=1
            if t1-t2<200:continue
            comparisons+=1
            cmp[partner].append(t1-l1)
            if t1<l1:
                loss+=1
                bigloss+=l1-t1>=60
                loss050+=l1-t1>=100
            else:
                num+=1
                hit[lead]+=1
    return dict(analysis=scenario,final=len(p),pairs=n,ratio10=events,eligible=eligible,JAK1_pref=comparisons,
        lower=loss,loss030=bigloss,loss050=loss050,retained=num,directions=sum(start.values()),n_starts=len(start),
        n_starts_success=len(hit),partners=len(cmp),repeat=sum(len(v)>1 for v in cmp.values()),
        switch=sum(min(v)<0<=max(v) for v in cmp.values()),switch030=sum(min(v)<=-60 and max(v)>=60 for v in cmp.values()),
        loss_pct=loss/comparisons*100,joint_pct=num/eligible*100,equal_start_pct=mean(hit[k]/start[k] for k in start)*100)
def graph(path):
    with gzip.open(path,'rt',encoding='utf8') as f:
        return {tuple(sorted(row.split('\t')[2:4])) for row in f}
def run():
    d,base,full,diff=load()
    fresh=graph(R/'JAK37.csv.gz')
    old=graph(jk.ROOT/'data/mmp/jak.csv.gz')
    orig=pooled_records(curate(base))
    p=pooled_records(curate(full))
    measures=[outcome(orig,old,'V14'),outcome(p,fresh,'expanded')]
    ref=pd.read_csv(R/'coverage.csv',index_col='metric')
    for stat in measures:
        for k,x in stat.items():
            if k!='analysis': assert math.isclose(x,ref.at[k,stat['analysis']],rel_tol=1e-9), (k,x,stat)
    # Apply the empirical overlap rule to binding Ki as a distinct assay type, keeping IC50 curation.
    ki=p.loc[p.standard_type.eq('Ki')&p.assay_type.eq('B')&p.iso.isin(['JAK1','JAK2'])].copy()
    renamed=ki.assign(standard_type='IC50')
    blocks,links=overlap_blocks(renamed)
    links.to_csv(R/'ki_overlap_links.csv',index=False)
    mask=pooled_records(renamed,blocks).activity_id
    dedup=p.loc[~p.activity_id.isin(ki.activity_id)|p.activity_id.isin(mask)]
    measures.append(outcome(dedup,fresh,'also_group_binding_Ki'))
    flagged=d.loc[(d.standard_type=='Ki')&d.potential_duplicate.eq(1),'activity_id']
    measures.append(outcome(p.loc[~p.activity_id.isin(flagged)],fresh,'omit_flagged_Ki'))
    for doc in ('CHEMBL5726043','CHEMBL3886737','CHEMBL5726217'):
        measures.append(outcome(p.loc[p.document_chembl_id.ne(doc)],fresh,'omit_'+doc))
    print(links.to_string(index=False))
    tbl=pd.DataFrame(measures)
    tbl.to_csv(R/'ki_sensitivity.csv',index=False,float_format='%.10g')
    print(tbl.to_string(index=False))
    # Sets here refer only to newly dual compound IDs. They are not source attributions for all four values.
    q=pd.read_csv(R/'affected_pairs_ticks.csv.gz')
    e=q.loc[q.new_pair].copy()
    c=pd.read_csv(R/'changed_compounds.csv').set_index('molecule_chembl_id')
    ids=diff.loc[diff.cid.isin(c.index[c.JAK2_v14.isna()])].groupby('cid').doc.agg(lambda x:'|'.join(sorted(set(x))))
    for i in (1,2):e['docs'+str(i)]=e['id'+str(i)].map(ids).fillna('')
    e['added_sources']=e.apply(lambda x:'|'.join(sorted(set(y for y in (x.docs1+'|'+x.docs2).split('|') if y))),axis=1)
    assert e.added_sources.ne('').all()
    e.groupby('added_sources').agg(n=('id1','size'),eligible=('eligible','sum'),pref=('JAK1_pref','sum'),ratio=('ratio10','sum'),ret=('retained','sum')).sort_values('n',ascending=False).to_csv(R/'new_pair_sources.csv')
    partners=e.loc[e.JAK1_pref]
    h=d.loc[d.cid.isin(set(partners.id1)|set(partners.id2)),['activity_id','assay','cid','doc','target','standard_type','nm','p100','potential_duplicate','patent_id','inchikey','smiles']]
    assert len(h)==8 and h.doc.nunique()==1 and h.standard_type.eq('Ki').all()
    h.to_csv(R/'new_comparator_records.csv',index=False)
    print('Verified all matching count/percentage fields by an independent graph loop.')
if __name__=='__main__':run()
