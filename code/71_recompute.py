"""Rebuild pair endpoints from eligible activities and decompose pre/post-filter rates by undirected key."""
from jak_endpoints import (ENDPOINTS, PROC, attach_endpoints, document_stats, endpoint_flags,
                           load_activities, wide_ticks, write_json)
import pandas as pd
from jak_endpoints import read_decompositions

d = load_activities()
flag = document_stats(d)
pairs = read_decompositions()
raw4 = attach_endpoints(pairs, wide_ticks(d)).dropna(subset=ENDPOINTS)
from source_curation import curate, pooled_records
kept = pooled_records(curate(d))
clean4 = attach_endpoints(pairs, wide_ticks(kept)).dropna(subset=ENDPOINTS)
clean = clean4.drop_duplicates("ukey").copy()
raw = raw4.drop_duplicates("ukey")
common = raw[raw.ukey.isin(clean.ukey)]
lost = raw[~raw.ukey.isin(clean.ukey)]
clean.to_parquet(PROC / "jak_pairs_clean_dedup.parquet", index=False)
raw4.to_parquet(PROC / "jak_pairs_raw4.parquet", index=False)

def summarize(df):
    counts = {k: int(v.sum()) for k, v in endpoint_flags(df).items()}
    return dict(n=len(df), events=counts, rate=100 * counts["ratio10"] / len(df), r=df.dp_JAK1.corr(df.dp_JAK2))

extra = kept[kept.document_chembl_id.ne("CHEMBL3886703")]
sensitivity = attach_endpoints(clean[["id1", "id2"]], wide_ticks(extra)).dropna(subset=ENDPOINTS)
out = {k: summarize(v) for k, v in dict(raw=raw, common_raw=common, lost=lost, clean=clean, extra_exclusion=sensitivity).items()}
out["raw_unique_pairs"], out["raw_unique_rate"] = len(raw), out["raw"]["rate"]
out["common_pairs"], out["common_raw_rate"] = len(common), out["common_raw"]["rate"]
out["dropped_pairs"], out["dropped_cliffs"], out["dropped_rate"] = len(lost), out["lost"]["events"]["ratio10"], out["lost"]["rate"]
out["clean_pairs"], out["clean_rate"] = len(clean), out["clean"]["rate"]
write_json("recompute_v3.json", out)
print({k:(v["n"],v["events"]["ratio10"]) for k,v in out.items() if isinstance(v,dict)})
