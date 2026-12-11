"""Original-source correction and empirical overlap blocks for JAK1/JAK2 binding IC50 data."""
from itertools import combinations
import numpy as np
import pandas as pd
from jak_endpoints import ROOT, document_stats

SU = "CHEMBL3886703"
SRC = ROOT/"data/raw/source_tables"
KEY = ["molecule_chembl_id", "iso", "standard_value"]

def binding12(d):
    return d.loc[d.assay_type.eq("B") & d.standard_type.eq("IC50") & d.iso.isin(["JAK1","JAK2"])].copy()

def curate(raw):
    d = raw.loc[~raw.document_chembl_id.isin(document_stats(raw).index)].copy()
    exact = pd.read_csv(SRC/"US9346810B2_exact.csv").melt(id_vars=["example","compound_id"], var_name="iso",value_name="standard_value")
    exact["iso"] = exact.iso.str.replace("_nM","",regex=False)
    exact = exact.rename(columns={"compound_id":"molecule_chembl_id"})
    su = d.loc[d.document_chembl_id.eq(SU) & d.standard_type.eq("IC50") & d.assay_type.eq("B")]
    su = su.merge(exact[KEY],on=KEY,how="inner").sort_values("activity_id").drop_duplicates(KEY)
    assert len(exact)==len(su)==18, "Mismatch with the source numerical table"
    return pd.concat([d.loc[d.document_chembl_id.ne(SU)],su],ignore_index=True)

def overlap_blocks(d):
    data = binding12(d)
    groups = {doc:set(g[KEY].itertuples(index=False,name=None)) for doc,g in data.groupby("document_chembl_id")}
    groups = {k:v for k,v in groups.items() if len(v)>=20}
    root = {doc:doc for doc in d.document_chembl_id.unique()}
    def find(doc):
        while root[doc]!=doc:
            doc=root[doc]
        return doc
    rows=[]
    for (left,x),(right,y) in combinations(groups.items(),2):
        z=x&y
        if len(z)<20 or len(z)<.8*min(len(x),len(y)):
            continue
        counts=[sum(t[1]==iso for t in z) for iso in ["JAK1","JAK2"]]
        if min(counts)<5 or len({t[0] for t in z})<10 or len({t[2] for t in z})<10:
            continue
        a,b=sorted([find(left),find(right)])
        root[b]=a
        rows.append((left,right,len(x),len(y),len(z),*counts,len({t[0] for t in z}),len({t[2] for t in z})))
    cols=["document_1","document_2","triples_1","triples_2","common_triples","common_JAK1","common_JAK2","common_compounds","common_concentrations"]
    return {doc:find(doc) for doc in root},pd.DataFrame(rows,columns=cols)

def pooled_records(d, mapping=None):
    """Keep maximal within-document multiplicity of identical values in a connected block."""
    if mapping is None:
        mapping,_=overlap_blocks(d)
    b=binding12(d)
    b["block"]=b.document_chembl_id.map(mapping)
    # Match identical reports across documents one occurrence at a time.
    b=b.sort_values(["document_chembl_id","activity_id"])
    b["occurrence"]=b.groupby(["document_chembl_id",*KEY],sort=False).cumcount()
    b=b.drop_duplicates(["block",*KEY,"occurrence"])
    other=d.loc[~(d.assay_type.eq("B") & d.standard_type.eq("IC50") & d.iso.isin(["JAK1","JAK2"]))]
    return pd.concat([other,b[d.columns]],ignore_index=True)
