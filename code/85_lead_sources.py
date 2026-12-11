"""Count the benefit of JAK1-preferring changes by pair, starting compound and source."""
import numpy as np
import pandas as pd
from jak_endpoints import (ROOT, PROC, RES, SCALE, ENDPOINTS, attach_endpoints, common_docs,
                           compound_doc_values, document_stats, load_activities, read_decompositions,
                           ticks, wide_ticks, within_publication, write_json)
from source_curation import SU, SRC, binding12, curate, overlap_blocks, pooled_records

KEY=["id1","id2"]
TARGET=["JAK1","JAK2"]

def profile(p):
    a,b,c,d=(ticks(p[x]) for x in ENDPOINTS)
    u,v=abs(a-b)<SCALE*np.log10(3),abs(c-d)<SCALE*np.log10(3)
    left=u & (c-d>=SCALE)
    right=v & (a-b>=SCALE)
    preferred=left|right
    gain=np.where(left,c-a,a-c)
    spare=np.where(left,b-d,d-b)
    retained=preferred & (gain>=0)
    potency=np.where(left,c,a)
    window=np.where(left,c-d,a-b)
    return pd.DataFrame(dict(eligible=u|v, preferred=preferred, retained=retained, equal=preferred&(gain==0),
                  lower=preferred&(gain<0), other_weaker=retained&(spare>0), gain030=preferred&(gain>=60),
                  gain050=preferred&(gain>=100), both030=preferred&(gain>=60)&(spare>=60),
                  profile25=retained&(potency>=SCALE*(9-np.log10(50)))&(window>=SCALE*np.log10(25)),
                  ratio_change=abs((a-b)-(c-d))>=SCALE),index=p.index)

def count(label,p):
    flags=profile(p)
    counts={col:int(flags[col].sum()) for col in flags}
    if label not in {"first_document","last_document","first_document_without_Su","old_within"}:
        counts["profile25"]=None  # an IC50 ceiling is defined only for binding IC50 measurements
    return dict(method=label,pairs=len(p),**counts)

def lead_units(p,name,structures):
    a,b,c,d=(ticks(p[x]) for x in ENDPOINTS)
    blocks=[]
    for col,start,opp,near,hit in [(1,p.id1,p.id2,abs(a-b)<SCALE*np.log10(3),(c-d>=SCALE)&(c>=a)),
                                   (2,p.id2,p.id1,abs(c-d)<SCALE*np.log10(3),(a-b>=SCALE)&(a>=c))]:
        blocks.append(pd.DataFrame(dict(parent=start[near],partner=opp[near],hit=hit[near])))
    directed=pd.concat(blocks)
    assert not directed.duplicated(["parent","partner"]).any()
    rates=directed.groupby("parent").hit.agg(["size","sum","mean"]).rename(columns={"size":"eligible_neighbours","sum":"qualifying_neighbours","mean":"fraction"})
    rates["scaffold"]=rates.index.map(structures.scaffold)
    rates.to_csv(RES/("TableS11_parents_"+name+".csv"),index_label="compound_id")
    return dict(eligible_pairs=int(profile(p).eligible.sum()),directed=len(directed),hits=int(directed.hit.sum()),
                parents=len(rates),positive_parents=int(rates.qualifying_neighbours.gt(0).sum()),
                equal_parent_percent=float(100*rates.fraction.mean()),median_parent_percent=float(100*rates.fraction.median()),
                scaffolds=int(rates.scaffold.nunique()),positive_scaffolds=int(rates.loc[rates.qualifying_neighbours.gt(0),"scaffold"].nunique()))

def annotated(keys,values,source):
    p=keys.copy()
    for side in (1,2):
        vals=values.reindex(pd.MultiIndex.from_arrays([p[f"id{side}"],p[source]]))
        for iso in TARGET:
            p[f"p_{iso}_{side}"]=vals[iso].to_numpy()/SCALE
    assert p[ENDPOINTS].notna().all().all()
    return p

def block_analysis(p,d,mapdoc):
    bio=binding12(d)
    values=compound_doc_values(bio)
    options=common_docs(p,values)
    choices=p[KEY].copy()
    choices["docs"]=options
    choices["pair_ix"]=np.arange(len(p))
    panel=choices[choices.docs.map(bool)].copy()
    last=annotated(panel.assign(doc=panel.docs.str[-1]),values,"doc")
    first=annotated(panel.assign(doc=panel.docs.str[0]),values,"doc")
    docs=panel.explode("docs").rename(columns={"docs":"doc"})
    docs["block"]=docs.doc.map(mapdoc)
    bk=docs.groupby(["pair_ix","block"],sort=False).agg(id1=("id1","first"),id2=("id2","first"),covering_documents=("doc","|".join)).reset_index()
    # A source block may contribute only when at least one actual document covers all four endpoints.
    bv=pooled_records(bio,mapdoc)
    bv["document_chembl_id"]=bv.document_chembl_id.map(mapdoc)
    B=annotated(bk,compound_doc_values(bv),"block")
    g=profile(B)
    B=B.join(g)
    B["block_count"]=B.groupby("pair_ix").block.transform("size")
    B["weight"]=1/B.block_count
    assert np.allclose(B.groupby("pair_ix").weight.sum(),1)
    B.to_parquet(RES/"TableS9_pair_source_blocks.parquet",index=False)
    add=pd.DataFrame({c:B[c]*B.weight for c in g})
    add["pairs"]=B.weight
    grouped=add.groupby(B.block).sum()
    grouped["eligible_pairs_unweighted"]=B.groupby("block").eligible.sum()
    grouped["hits_unweighted"]=B.groupby("block").retained.sum()
    grouped["members"]=["|".join(sorted(doc for doc,grp in mapdoc.items() if grp==i)) for i in grouped.index]
    grouped.to_csv(RES/"TableS9_source_blocks.csv",index_label="block")
    totals=grouped[list(g)+["pairs"]].sum()
    assert np.isclose(totals.pairs,len(panel))
    def omit(excl):
        remaining=B.loc[~B.block.isin(excl)]
        weights=1/remaining.groupby("pair_ix").block.transform("size")
        elig=(weights*remaining.eligible).sum()
        hits=(weights*remaining.retained).sum()
        return dict(pairs=int(remaining.pair_ix.nunique()),eligible=float(elig),retained=float(hits),percent=float(100*hits/elig))
    leave=[dict(omitted=block,**omit([block])) for block in grouped.index]
    pd.DataFrame(leave).to_csv(RES/"TableS9_leave_one_block_out.csv",index=False)
    leaders=grouped.retained.nlargest(2).index.tolist()
    rng=np.random.default_rng(0)
    selected=rng.integers(0,len(grouped),(4000,len(grouped)))
    draws=grouped[["eligible","retained"]].to_numpy()[selected].sum(axis=1)
    ci=np.percentile(100*draws[:,1]/draws[:,0],[2.5,97.5])
    panel_p=p.iloc[panel.pair_ix]
    remote=p.iloc[choices.loc[~choices.docs.map(bool),"pair_ix"]]
    compare=[count("pooled_inside_panel",panel_p),count("first_document",first),count("last_document",last),count("pooled_outside_panel",remote)]
    idx=first.set_index("pair_ix")
    lf=profile(idx);pf=profile(panel_p.reset_index(drop=True));pf.index=lf.index
    top_effect=omit(leaders)
    a=profile(last);z=profile(first)
    return dict(total_blocks=len(grouped),hit_blocks=int(grouped.retained.gt(0).sum()),multi_docs=int(panel.docs.map(len).gt(1).sum()),
                multi_blocks=int(B.groupby("pair_ix").size().gt(1).sum()),coobservations=len(B),
                weighted={k:float(n) for k,n in totals.items()},bootstrap_ci=ci.tolist(),leave_one_range=[min(x["percent"] for x in leave),max(x["percent"] for x in leave)],
                top_blocks=leaders,top_share=float(100*grouped.loc[leaders,"retained"].sum()/totals.retained),
                omit_top_two=top_effect,omit_su=omit([mapdoc[SU]]),first_last_changes=int((a.retained!=z.retained).sum()),
                pooled_only_within_panel=int((pf.retained&~lf.retained).sum()),first_only_within_panel=int((~pf.retained&lf.retained).sum()),
                compares=compare),first

def audit_old(old,keys):
    # Reconstruct the old endpoint assignments even for compounds lost in the source correction.
    hits=within_publication(keys,old)
    h=profile(hits)
    data=hits.loc[hits.doc.eq(SU)&h.retained].copy()
    source=pd.read_csv(SRC/"US9346810B2_interval_compounds.csv").set_index("compound_id")
    a,b,c,d=[ticks(data[col]) for col in ENDPOINTS]
    near_first=abs(a-b)<SCALE*np.log10(3)
    data["start"]=np.where(near_first,data.id1,data.id2)
    data["partner"]=np.where(near_first,data.id2,data.id1)
    assert len(data)==50 and set(data.start)|set(data.partner)==set(source.index)
    for col in ["start","partner"]:
        for field in source:
            data[col+"_"+field]=data[col].map(source[field])
    assert (data[["start_JAK1_lower_nM","start_JAK2_lower_nM","partner_JAK1_lower_nM"]]==1).all().all()
    assert (data[["start_JAK1_upper_exclusive_nM","start_JAK2_upper_exclusive_nM","partner_JAK1_upper_exclusive_nM"]]==100).all().all()
    assert data.partner_JAK2_lower_nM.eq(100).all() and data.partner_JAK2_upper_exclusive_nM.eq(1000).all()
    # Same ranges admit both (10,10)->(10,200), which qualifies, and (10,10)->(99,101), which fails.
    data["interval_conclusion"]="indeterminate"
    data[["start","partner"]+[c for c in data if c.startswith(("start_","partner_"))]+ENDPOINTS+["interval_conclusion"]].to_csv(RES/"TableS10_50_interval_pairs.csv",index=False)
    return dict(pairs=len(data),parents=data.start.nunique(),partners=data.partner.nunique(),indeterminate=len(data),
                historical_pooled=count("old_pooled",attach_endpoints(keys,wide_ticks(old)).dropna(subset=ENDPOINTS)),
                historical_same_document=count("old_within",hits))

def main():
    raw=load_activities()
    old=raw.loc[~raw.document_chembl_id.isin(document_stats(raw).index)]
    d=curate(raw)
    mapdoc,overlap=overlap_blocks(d)
    overlap.to_csv(RES/"TableS9_overlap_links.csv",index=False)
    corrected=pooled_records(d,mapdoc)
    p=pd.read_parquet(PROC/"jak_pairs_clean_dedup.parquet").reset_index(drop=True)
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    structs=pd.read_parquet(PROC/"jak_wide.parquet").set_index("molecule_chembl_id")
    ids=set(p.id1)|set(p.id2)
    structs=structs.loc[structs.index.isin(ids)].copy()
    structs["scaffold"]=structs.smiles.map(lambda smi: MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(smi)))
    keys=read_decompositions()[KEY].copy()
    keys["u"]=[tuple(sorted(x)) for x in keys.itertuples(index=False,name=None)]
    keys=keys.drop_duplicates("u")[KEY]
    def pooled(data):
        return attach_endpoints(keys,wide_ticks(data)).dropna(subset=ENDPOINTS)
    sour,first=block_analysis(p,d,mapdoc)
    audit=audit_old(old,keys)
    comparisons=[count("corrected_pooled",p),count("point_correction_only",pooled(d)),count("whole_Su_exclusion",pooled(corrected.loc[corrected.document_chembl_id.ne(SU)])),*sour["compares"]]
    comparisons.append(count("first_document_without_Su",within_publication(p[KEY],d.loc[d.document_chembl_id.ne(SU)])))
    outcomes=pd.DataFrame(comparisons)
    for criterion in ["retained","gain030","gain050","both030","profile25"]:
        outcomes[criterion+"_percent"]=100*outcomes[criterion]/outcomes.eligible
    outcomes.to_csv(RES/"TableS11_profiles.csv",index=False)
    groups=pd.Series(mapdoc).value_counts()
    precision=raw_nm_profile(first,binding12(d))
    info=dict(source=sour,interval_audit=audit,source_records=dict(before=len(old),su_original=int(old.document_chembl_id.eq(SU).sum()),
        su_exact=int(d.document_chembl_id.eq(SU).sum()),after_su=len(d),pooled=len(corrected),removed_overlap=len(d)-len(corrected),
        groups=int(groups.gt(1).sum()),documents_grouped=int(groups.loc[groups.gt(1)].sum()),edges=len(overlap)),profiles=comparisons,
        lead_units={key:lead_units(f,key,structs) for key,f in [("pooled",p),("first_document",first)]},raw_nm_first_document=precision)
    write_json("lead_source_audit.json",info)
    print(outcomes[["method","pairs","eligible","retained","both030","profile25"]].to_string(index=False))
    print(info["lead_units"])

def raw_nm_profile(local,bio):
    from decimal import Decimal
    def middle_product(v):
        x=sorted(Decimal(str(n)) for n in v)
        return x[(len(x)-1)//2]*x[len(x)//2]
    sq=bio.groupby(["molecule_chembl_id","document_chembl_id","iso"]).standard_value.agg(middle_product).unstack()
    a,b,c,d=(sq[iso].reindex(pd.MultiIndex.from_arrays([local[f"id{i}"],local.doc])).to_numpy() for i in (1,2) for iso in TARGET)
    u=(a<9*b)&(b<9*a);v=(c<9*d)&(d<9*c)
    hit=(u&(d>=625*c)&(c<=2500)&(c<=a))|(v&(b>=625*a)&(a<=2500)&(a<=c))
    return dict(eligible=int((u|v).sum()),profile25=int(hit.sum()))

if __name__=="__main__":
    main()
