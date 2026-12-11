"""Independently verify decoded endpoints, source weights and figure source tables."""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import json
import zipfile

import numpy as np
import pandas as pd
from jak_endpoints import PROC, RES, ROOT


def result(name):
    return json.loads((RES/name).read_text(encoding="utf-8"))


def check_profile(group, row):
    """Recompute directional counts by comparing both orientations in decimal arithmetic."""
    j1, j2, k1, k2 = [group[col].map(lambda v: Decimal(str(v))) for col in
                       ("p_JAK1_1", "p_JAK2_1", "p_JAK1_2", "p_JAK2_2")]
    a, b = j1-j2, k1-k2
    if row.target == "JAK1":
        target_a, target_b, other_a, other_b = j1, k1, j2, k2
    else:
        a, b = -a, -b
        target_a, target_b, other_a, other_b = j2, k2, j1, k1
    near_a, near_b = a.abs() < Decimal(3).log10(), b.abs() < Decimal(3).log10()
    prefer_b, prefer_a = near_a & (b >= 1), near_b & (a >= 1)
    keep_b = prefer_b & (target_b >= target_a)
    keep_a = prefer_a & (target_a >= target_b)
    counts = dict(
        eligible=(near_a | near_b).sum(),
        either_isoform=((near_a & (b.abs() >= 1)) | (near_b & (a.abs() >= 1))).sum(),
        preferred=(prefer_a | prefer_b).sum(),
        target_higher=((prefer_b & (target_b > target_a)) | (prefer_a & (target_a > target_b))).sum(),
        target_equal=((prefer_a | prefer_b) & (target_a == target_b)).sum(),
        target_lower=((prefer_b & (target_b < target_a)) | (prefer_a & (target_a < target_b))).sum(),
        retained=(keep_a | keep_b).sum(),
        retained_other_weaker=((keep_b & (other_b < other_a)) | (keep_a & (other_a < other_b))).sum())
    for key, value in counts.items():
        assert getattr(row, key) == value, (row.cohort, row.target, key, value)
    for key in ("either_isoform", "preferred", "retained", "retained_other_weaker"):
        np.testing.assert_allclose(getattr(row, key+"_pct_eligible"), 100*counts[key]/counts["eligible"], atol=.00005, rtol=0)


def main():
    pair=pd.read_parquet(PROC/"jak_pairs_clean_dedup.parquet")
    c=["p_JAK1_1","p_JAK2_1","p_JAK1_2","p_JAK2_2"]
    q=[pair[col].map(lambda v:Decimal(str(v))) for col in c]
    a,b=q[1]-q[0],q[3]-q[2]
    ratio=(b-a).abs()>=1
    sign=(a*b)<0
    strict=((a<=-1)&(b>=1))|((a>=1)&(b<=-1))
    near=(a.abs()<Decimal(3).log10())|(b.abs()<Decimal(3).log10())
    hit=near&((a.abs()>=1)|(b.abs()>=1))
    assert (len(pair),ratio.sum(),sign.sum(),(ratio&sign).sum(),strict.sum(),near.sum(),hit.sum())==(103929,3997,5908,1309,14,32365,4113)
    records=pd.read_csv(RES/"TableS7_preference_transition.csv",keep_default_na=False)
    ordered={(u,v) if abs(x)<abs(y) else (v,u) for u,v,x,y in zip(pair.id1[hit],pair.id2[hit],a[hit],b[hit])}
    assert len(ordered)==len(records) and ordered==set(zip(records.weak_id,records.selective_id))
    maps=pd.read_parquet(PROC/"jak_four_endpoint_sources.parquet")
    common=pair.merge(maps.loc[maps.source_ids.ne(""),["id1","id2"]],on=["id1","id2"],validate="one_to_one")
    local=pd.read_parquet(PROC/"jak_within_doc_ic50.parquet")
    cohorts={"Pooled":pair,"Pooled, common source":common,"Within-publication binding IC50":local}
    for row in pd.read_csv(RES/"TableS7_target_profiles.csv").itertuples():
        check_profile(cohorts[row.cohort],row)
    localhits=pd.read_csv(RES/"TableS7_within_source_IC50.csv")
    assert len(localhits)==len(localhits.drop_duplicates(["weak_id","selective_id"]))==3213
    for key,sub in cohorts.items():
        assert not sub.duplicated(["id1","id2"]).any()

    audit=result("lead_source_audit.json")
    old=audit["interval_audit"]
    assert old["historical_pooled"]["retained"]==1937 and old["historical_same_document"]["retained"]==1756
    assert (old["parents"],old["partners"],old["indeterminate"])==(11,9,50)
    bounds=pd.read_csv(RES/"TableS10_50_interval_pairs.csv")
    assert len(bounds)==len(bounds.drop_duplicates(["start","partner"]))==50
    # Confirm all patent-to-archive links against independently canonicalised full structures.
    from rdkit import Chem
    structures=pd.read_parquet(PROC/"jak_wide.parquet").set_index("molecule_chembl_id").smiles
    for t in pd.read_csv(ROOT/"data/raw/source_tables/US9346810B2_interval_compounds.csv").itertuples():
        assert Chem.MolToInchiKey(Chem.MolFromSmiles(structures[t.compound_id]))==t.inchikey
    child=pd.read_csv(ROOT/"data/raw/source_tables/US20160272632A1_examples.csv").set_index("example")
    assert child.at["2-3","jak2_relation"]==">" and child.at["2-3","jak2_ic50_nM"]==1496
    for ex,expected in [("2-5",1),("2-3",0)]:
        ids={child.at["2-1","compound_id"],child.at[ex,"compound_id"]}
        assert (pair.id1.isin(ids)&pair.id2.isin(ids)).sum()==expected
    assert result("family_overlap_sensitivity.json")["additional_collapsed_rows"]==1176
    fixed=pd.read_csv(RES/"TableS11_profiles.csv").set_index("method")
    assert tuple(fixed.loc["first_document",["pairs","eligible","retained","profile25"]])==(84751,19247,1706,313)
    assert tuple(fixed.loc["pooled_inside_panel",["pairs","eligible","retained"]])==(84751,20336,2125)
    assert tuple(fixed.loc["last_document",["pairs","eligible","retained"]])==(84751,20353,2130)
    assert tuple(fixed.loc["pooled_outside_panel",["pairs","eligible","retained"]])==(19178,12029,182)
    p=fixed.loc["corrected_pooled"]
    assert tuple(p[["eligible","preferred","retained","other_weaker","gain030","gain050","both030"]])==(32365,3225,2307,1552,1761,1408,633)
    assert audit["raw_nm_first_document"]=={"eligible":19405,"profile25":302}
    edges=pd.read_parquet(RES/"TableS9_pair_source_blocks.parquet")
    assert np.allclose(edges.groupby("pair_ix").weight.sum(),1) and edges.pair_ix.nunique()==len(local)
    assert not edges.duplicated(["pair_ix","block"]).any()
    z=(edges[c].to_numpy()*200).round().astype(int)
    x,y,m,n=z.T
    first=(abs(x-y)<200*np.log10(3));second=(abs(m-n)<200*np.log10(3))
    keep=(first&(m-n>=200)&(m>=x))|(second&(x-y>=200)&(x>=m))
    assert np.all(edges.retained==keep) and np.all(edges.eligible==(first|second))
    assert np.isclose(edges.loc[keep,"weight"].sum(),2134.5) and np.isclose(edges.loc[first|second,"weight"].sum(),20353.5)
    pars=pd.read_csv(RES/"TableS11_parents_pooled.csv")
    assert (len(pars),pars.eligible_neighbours.sum(),pars.qualifying_neighbours.sum(),pars.qualifying_neighbours.gt(0).sum())==(2123,47462,2307,359)
    assert abs((pars.qualifying_neighbours/pars.eligible_neighbours).mean()*100-3.02060495069)<1e-9
    orig=pd.read_csv(RES/"TableS9_original_table_checks.csv")
    assert len(orig)==40 and orig.groupby(["example","target"]).standard_nM.nunique().eq(1).all() and orig.activity_ids.notna().all()
    bins=pd.read_csv(PROC/"binned_documents.csv")
    assert (len(bins),bins.n.sum(),bins.midpoints_only.sum())==(42,11380,13)
    assert sorted(pd.read_csv(RES/"strict_reversals.csv").evidence.value_counts())==[5,9]
    assert set(map(bool,pd.read_csv(RES/"TableS10_50_interval_pairs.csv").interval_conclusion.eq("indeterminate")))=={True}
    j=audit["source_records"]
    assert (j["before"],j["after_su"],j["pooled"],j["removed_overlap"])==(40921,40509,38427,2082)
    assert (j["groups"],j["documents_grouped"],j["edges"])==(9,23,20)
    grid=pd.read_csv(RES/"Figure4_raw_threshold_grid.csv")
    selected=grid.loc[(grid.max_IC50_nM==50)&(grid.min_window_fold==25)].iloc[0]
    assert (selected.qualifying,selected.eligible)==(302,19405)
    agreement=result("Figure4_precision_agreement.json")
    assert agreement["matrix_rows_raw_cols_rounded"]==[[84438,11],[0,302]]
    curve=pd.read_csv(RES/"Figure4_gain_curve.csv")
    for cohort,k,n in [("Pooled",2307,32365),("First-document IC50",1706,19247)]:
        v=curve.loc[curve.cohort.eq(cohort)].sort_values("min_gain")
        np.testing.assert_allclose(v.iloc[0].percent,100*k/n)
        assert (np.diff(v.percent)<=1e-12).all()
    print("Verified raw-record endpoints, parent/source weights, 50 interval audits, original patent checks and the added threshold panels.")

if __name__=="__main__":
    main()
