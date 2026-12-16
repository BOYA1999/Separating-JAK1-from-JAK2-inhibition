"""Coverage sensitivity for the V14 JAK analysis. Run from this folder or via absolute path."""
import sys
sys.dont_write_bytecode=True
from rebuild_graph import load,jk,pd,R,V
from source_curation import curate,pooled_records,overlap_blocks,binding12
import numpy as np
import json,hashlib
def keys(graph):
    graph=graph[['id1','id2']].copy()
    graph['key']=[jk.pair_key(a,b) for a,b in zip(graph.id1,graph.id2)]
    return graph.drop_duplicates('key').set_index('key').sort_index()
def analyte(raw,graph,label):
    attrs={'analysis':label,'raw':len(raw),'documents_before':raw.document_chembl_id.nunique()}
    screened=jk.document_stats(raw)
    d=curate(raw)
    groups,links=overlap_blocks(d)
    p=pooled_records(d,groups)
    w=jk.wide_ticks(p).dropna(subset=['JAK1','JAK2'])
    attrs.update(screened_documents=len(screened),screened_rows=screened.n.sum(),after_screen=len(raw)-screened.n.sum(),
        after_correction=len(d),overlap_removed=len(d)-len(p),final=len(p),documents_after=p.document_chembl_id.nunique(),
        dual_compounds=len(w))
    z=graph.loc[graph.id1.isin(w.index)&graph.id2.isin(w.index)].copy()
    for id in (1,2):
        for kinase in ('JAK1','JAK2'):
            z[f'{kinase}_{id}']=z[f'id{id}'].map(w[kinase]).astype(int)
    z['common_doc']=[bool(x) for x in jk.common_docs(z,jk.compound_doc_values(d))]
    z['common_ic50']=[bool(x) for x in jk.common_docs(z,jk.compound_doc_values(binding12(d)))]
    x=z.JAK2_1-z.JAK1_1
    y=z.JAK2_2-z.JAK1_2
    z['ratio10']=(x-y).abs()>=200
    z['sign']=x*y<0
    z['reversal']=z.sign&(x.abs()>=200)&(y.abs()>=200)
    z['start1']=x.abs()<np.log10(3)*200
    z['start2']=y.abs()<np.log10(3)*200
    z['eligible']=z.start1|z.start2
    z['JAK1_pref']=(z.start1&(y<=-200))|(z.start2&(x<=-200))
    z['either']=z.JAK1_pref|(z.start1&(y>=200))|(z.start2&(x>=200))
    z['delta1']=np.where(z.start1,1,-1)*(z.JAK1_2-z.JAK1_1)
    z['delta2']=np.where(z.start1,1,-1)*(z.JAK2_2-z.JAK2_1)
    z['retained']=z.JAK1_pref&(z.delta1>=0)
    z['lower']=z.JAK1_pref&(z.delta1<0)
    z['loss030']=z.JAK1_pref&(z.delta1<=-60)
    z['both_weaker2']=z.retained&(z.delta2<0)
    attrs.update(pairs=len(z),pair_compounds=len(set(z.id1)|set(z.id2)),r=np.corrcoef(z.JAK1_2-z.JAK1_1,z.JAK2_2-z.JAK2_1)[0,1],
        ratio10_and_sign=(z.ratio10&z.sign).sum(),ratio10_and_retained=(z.ratio10&z.retained).sum(),
        improved=(z.JAK1_pref & z.delta1.gt(0)).sum(),equal=(z.JAK1_pref & z.delta1.eq(0)).sum(),
        loss050=(z.JAK1_pref&z.delta1.le(-100)).sum(),gain030=(z.JAK1_pref&z.delta1.ge(60)).sum(),gain050=(z.JAK1_pref&z.delta1.ge(100)).sum(),
        both030=(z.JAK1_pref&z.delta1.ge(60)&z.delta2.le(-60)).sum())
    attrs.update({k:z[k].sum() for k in ['common_doc','common_ic50','ratio10','sign','reversal','eligible','either','JAK1_pref','retained','lower','loss030','both_weaker2']})
    starts=pd.concat([z.loc[z[f'start{i}'],[f'id{i}','retained']].rename(columns={f'id{i}':'start'}) for i in (1,2)],ignore_index=True)
    frac=starts.groupby('start').retained.mean()
    assert len(starts)==z.eligible.sum()+(z.start1&z.start2).sum() and starts.retained.sum()==z.retained.sum()
    prs=z[z.JAK1_pref].copy()
    prs['start']=np.where(prs.start1,prs.id1,prs.id2)
    prs['partner']=np.where(prs.start1,prs.id2,prs.id1)
    cmp=prs.groupby('partner').delta1.agg(['size','min','max'])
    attrs.update(directions=len(starts),n_starts=len(frac),n_starts_success=(frac>0).sum(),directions_pct=100*starts.retained.mean(),
        equal_start_pct=100*frac.mean(),median_start_pct=100*frac.median(),partners=len(cmp),repeat=(cmp['size']>=2).sum(),
        switch=((cmp['min']<0)&(cmp['max']>=0)).sum(),switch030=((cmp['min']<=-60)&(cmp['max']>=60)).sum(),
        loss_pct=100*z.lower.sum()/z.JAK1_pref.sum(),joint_pct=100*z.retained.sum()/z.eligible.sum(),ratio10_pct=100*z.ratio10.mean())
    return attrs,z,w,links,screened,p
def main():
    d,base,full,diff=load()
    old=keys(jk.read_decompositions())
    fresh=keys(pd.read_csv(R/'JAK37.csv.gz',sep='\t',header=None,names=['s1','s2','id1','id2','transf','core'],usecols=['id1','id2']))
    assert len(old.index.difference(fresh.index))==0
    old_ids=set(base.groupby('molecule_chembl_id').iso.nunique().loc[lambda x:x>=2].index)
    assert set(fresh[fresh.id1.isin(old_ids)&fresh.id2.isin(old_ids)].index)==set(old.index)
    # Keep v14 orientation on existing pairs. All count endpoints are independent of ordering.
    fresh.loc[old.index,['id1','id2']]=old[['id1','id2']].values
    print('V14 raw graph',len(old),'Expanded raw graph',len(fresh),flush=True)
    o,z0,w0,links0,f0,p0=analyte(base,old,'V14')
    n,z1,w1,links1,f1,p1=analyte(full,fresh,'expanded')
    assert (o['pairs'],o['ratio10'],o['eligible'],o['JAK1_pref'],o['retained'],o['switch'],o['switch030'])==(103929,3997,32365,3225,2307,147,93)
    assert set(f0.index)==set(f1.index)
    pd.testing.assert_frame_equal(links0,links1)
    assert set(binding12(p0).activity_id)==set(binding12(p1).activity_id)
    assert set(z0[z0.common_ic50].index)==set(z1[z1.common_ic50].index)
    assert set(z0.index)<=set(z1.index)
    summ=pd.DataFrame([o,n]).set_index('analysis').T
    summ['difference']=summ.expanded-summ.V14
    summ.to_csv(R/'coverage.csv',index_label='metric',float_format='%.10g')
    print(summ.to_string(),flush=True)
    relevant=w1.index.difference(w0.index).union(w0.index[w0.JAK2!=w1.reindex(w0.index).JAK2])
    c=pd.concat([w0[['JAK1','JAK2']].add_suffix('_v14'),w1[['JAK1','JAK2']].add_suffix('_expanded')],axis=1).loc[relevant]/200
    c['in_pair_v14']=c.index.isin(set(z0.id1)|set(z0.id2))
    c['in_pair_expanded']=c.index.isin(set(z1.id1)|set(z1.id2))
    c['new_activity_ids']=diff.groupby('cid').activity_id.agg(lambda x:'|'.join(map(str,x))).reindex(c.index)
    c.to_csv(R/'changed_compounds.csv')
    subset=['ratio10','eligible','JAK1_pref','retained','lower','loss030','both_weaker2','sign','reversal','common_doc','common_ic50']
    affected=~z1.index.isin(z0.index)|z1.id1.isin(relevant)|z1.id2.isin(relevant)
    z2=z1.loc[affected,['id1','id2','JAK1_1','JAK2_1','JAK1_2','JAK2_2',*subset]].copy()
    z2['new_pair']=~z2.index.isin(z0.index)
    z2=z2.join(z0[['JAK2_1','JAK2_2',*subset]].add_suffix('_v14'),how='left')
    z2.to_csv(R/'affected_pairs_ticks.csv.gz',index=False)
    trans=[]
    for k in subset:
        revised=z1.loc[z0.index,k]
        assert len(revised)==len(z0)
        trans.append(dict(metric=k,unchanged_yes=(z0[k]&revised).sum(),lost=(z0[k]&~revised).sum(),gained=(~z0[k]&revised).sum(),
            unchanged_no=(~z0[k]&~revised).sum(),new_pairs_yes=z2.loc[z2.new_pair,k].sum(),new_pairs_no=(~z2.loc[z2.new_pair,k]).sum()))
    t=pd.DataFrame(trans)
    t.to_csv(R/'pair_changes.csv',index=False)
    print(t.to_string(index=False),flush=True)
    diff=diff.copy()
    diff['retained']=diff.activity_id.isin(p1.activity_id)
    diff['new_cid']=~diff.cid.isin(base.molecule_chembl_id)
    diff['new_doc']=~diff.doc.isin(base.document_chembl_id)
    diff['affects_dual_id']=diff.cid.isin(c.index)
    diff.to_csv(R/'added_activity_ledger.csv',index=False)
    diff.groupby('doc').agg(n=('cid','size'),compounds=('cid','nunique'),remaining=('retained','sum'),new_doc=('new_doc','first'),doi=('doi','first'),patent=('patent_id','first')).to_csv(R/'added_sources.csv')
    print('Existing pairs affected',len(z2)-z2.new_pair.sum(),'New pairs',z2.new_pair.sum(),'New compounds',len(w1.index.difference(w0.index)),flush=True)
if __name__=='__main__':main()
