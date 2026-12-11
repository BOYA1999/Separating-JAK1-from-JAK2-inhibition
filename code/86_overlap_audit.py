"""Per-activity provenance, sensitivity to block construction and comparison of two series."""
import importlib
from jak_endpoints import *
from source_curation import *
lead=importlib.import_module("85_lead_sources")
raw=load_activities()
d=curate(raw)
mapping,links=overlap_blocks(d)
pooled=pooled_records(d,mapping)
p=pd.read_parquet(PROC/"jak_pairs_clean_dedup.parquet")
keys=p[["id1","id2"]]
b=binding12(d)
b["block"]=b.document_chembl_id.map(mapping)
b["occurrence"]=b.sort_values(["document_chembl_id","activity_id"]).groupby(["document_chembl_id",*KEY],sort=False).cumcount()
b["used_in_pooled"]=b.activity_id.isin(pooled.activity_id)
blocks=pd.Series(mapping).value_counts()
marked=b[b.block.isin(blocks[blocks.gt(1)].index)].copy()
marked["other_document_reports"]=marked.groupby(["block",*KEY,"occurrence"]).document_chembl_id.transform(lambda s:"|".join(sorted(set(s))))
marked[["block","document_chembl_id","assay_chembl_id","activity_id",*KEY,"occurrence","other_document_reports","used_in_pooled"]].to_csv(RES/"TableS9_overlap_activities.csv",index=False)
def restricted_map(cut):
    parent={doc:doc for doc in mapping}
    def root(x):
        while parent[x]!=x:x=parent[x]
        return x
    for row in links.itertuples():
        if row.common_triples/min(row.triples_1,row.triples_2)>=cut:
            x,y=sorted((root(row.document_1),root(row.document_2)))
            parent[y]=x
    return {doc:root(doc) for doc in parent}
rows=[]
for name,mp in [("no cross-document collapsing",{k:k for k in mapping}),
                ("audited large block only",{k:("CHEMBL3886441" if k=="CHEMBL5725597" else k) for k in mapping}),
                ("80% smaller-source coverage",mapping),("90% smaller-source coverage",restricted_map(.90)),
                ("95% smaller-source coverage",restricted_map(.95)),("100% smaller-source coverage",restricted_map(1))]:
    keep=pooled_records(d,mp)
    frame=attach_endpoints(keys,wide_ticks(keep)).dropna(subset=ENDPOINTS)
    rows.append(dict(lead.count(name,frame),records=len(keep)))
pd.DataFrame(rows).to_csv(RES/"TableS9_overlap_sensitivity.csv",index=False)
cases=pd.read_csv(SRC/"US9216999B2_examples.csv")
for row in cases.itertuples():
    for target in ["JAK1","JAK2"]:
        ids=b.loc[b.document_chembl_id.eq("CHEMBL3886441") & b.molecule_chembl_id.eq(row.compound_id) & b.iso.eq(target)]
        assert getattr(row,target+"_nM") in set(ids.standard_value)
edge=p[p.id1.isin(cases.compound_id)&p.id2.isin(cases.compound_id)]
assert len(edge)==1 and lead.profile(edge).retained.all()
blockrows=pd.read_parquet(RES/"TableS9_pair_source_blocks.parquet")
caseids=["CHEMBL3886441","CHEMBL5726986"]
f=blockrows[~blockrows.block.isin(caseids)].copy()
w=1/f.groupby("pair_ix").block.transform("size")
main=lead.profile(p)
write_json("independent_series_checks.json",dict(qualify_in_both=int((main.ratio_change&main.retained).sum()),
   after_omitting_both_illustrated_series=dict(eligible=float((w*f.eligible).sum()),retained=float((w*f.retained).sum()),pairs=int(f.pair_ix.nunique())),
   case_block_counts=[{"block":i,"all_pairs":int(len(g)),"eligible":int(g.eligible.sum()),"retained":int(g.retained.sum())}
        for i,g in blockrows.loc[blockrows.block.isin(caseids)].groupby("block")],
   actual_example_edge=edge[["id1","id2","transf"]].iloc[0].to_dict()))

# Both original patent tables print these same example numbers and concentrations in µM.
check=pd.read_csv(SRC/"Hayashi_patents_overlap.csv")
trace=[]
for row in check.itertuples():
    for doc in ["CHEMBL3886441","CHEMBL5725597"]:
        for iso in ["JAK1","JAK2"]:
            nm=getattr(row,iso+"_nM")
            m=b[b.molecule_chembl_id.eq(row.compound_id)&b.document_chembl_id.eq(doc)&b.iso.eq(iso)&b.standard_value.eq(nm)]
            assert len(m)>0,(row.example,doc,iso)
            trace.append(dict(example=row.example,compound_id=row.compound_id,pubchem_cid=row.pubchem_cid,
                        patent_1="US9216999B2",patent_2="US9556187B2",target=iso,printed_uM=nm/1000,standard_nM=nm,
                        document_id=doc,activity_ids="|".join(map(str,sorted(m.activity_id)))))
pd.DataFrame(trace).to_csv(RES/"TableS9_original_table_checks.csv",index=False)


# Apply the same occurrence-matching rule to additional kinases as a family sensitivity.
all_binding=d.loc[d.standard_type.eq("IC50") & d.assay_type.eq("B")].copy()
all_binding["block"]=all_binding.document_chembl_id.map(mapping)
all_binding=all_binding.sort_values(["document_chembl_id","activity_id"])
all_binding["occurrence"]=all_binding.groupby(["document_chembl_id",*KEY]).cumcount()
unique=all_binding.drop_duplicates(["block",*KEY,"occurrence"])
other=d.loc[~(d.standard_type.eq("IC50") & d.assay_type.eq("B"))]
all_corrected=pd.concat([other,unique[d.columns]],ignore_index=True)
famkeys=read_decompositions()
def extra_family(records):
    pf=attach_endpoints(famkeys,wide_ticks(records)).drop_duplicates("ukey")
    complete=pf.dropna(subset=[f"p_{iso}_{i}" for i in (1,2) for iso in ISO])
    rows=[]
    for label,cohort in [("JAK1/JAK2 cohort",pf.dropna(subset=ENDPOINTS)),("All eligible for each target pair",pf),("Common four-isoform panel",complete)]:
        for first,second in combinations(ISO,2):
            endpoints=[f"p_{iso}_{i}" for iso in [first,second] for i in [1,2]]
            s=cohort.dropna(subset=endpoints)
            a,b=selectivity_ticks(s,first,second)
            n=len(s);k=int((abs(b-a)>=SCALE).sum())
            rows.append(dict(cohort=label,pair=second+"/"+first,n=n,events=k,rate=100*k/n,r=s["dp_"+first].corr(s["dp_"+second])))
    return pd.DataFrame(rows)
four=extra_family(all_corrected)
old=pd.read_csv(RES/"family_denominators.csv")[["cohort","pair","n","events","ratio10","r"]]
full=old.merge(four,on=["cohort","pair","n"],suffixes=("_primary","_four_target"),validate="one_to_one")
full["rate_difference_pp"]=full.rate-full.ratio10
full.to_csv(RES/"TableS2_four_target_overlap.csv",index=False)
write_json("family_overlap_sensitivity.json",dict(additional_collapsed_rows=len(pooled)-len(all_corrected),
    largest_absolute_rate_difference_pp=float(full.rate_difference_pp.abs().max()),
    common_panel_rank_correlation=float(four.loc[four.cohort.eq("Common four-isoform panel"),["rate","r"]].corr(method="spearman").iloc[0,1])))
