"""Comprehensive summary for the V3 revision (JAK-only, corrected fields)."""
import os, glob, json
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "results")
RAW = os.path.join(ROOT, "data", "raw", "chembl")
JAK = {"CHEMBL2835": "JAK1", "CHEMBL2971": "JAK2", "CHEMBL2148": "JAK3", "CHEMBL3553": "TYK2"}

from jak_endpoints import document_stats, endpoint_flags, load_activities

d = load_activities()
binned = document_stats(d)
from source_curation import curate, pooled_records
dc = pooled_records(curate(d))
S = {"raw_records": len(d), "raw_documents": d.document_chembl_id.nunique(),
     "binned_documents": len(binned), "binned_records": int(binned.n.sum()),
     "clean_records": len(dc), "clean_documents": dc.document_chembl_id.nunique()}
for tid, iso in JAK.items():
    S[f"compounds_{iso}"] = int(dc[dc.target_chembl_id == tid].molecule_chembl_id.nunique())

p = pd.read_parquet(os.path.join(PROC, "jak_pairs_clean_dedup.parquet"))
S["pairs"] = int(len(p)); S["pairs_compounds"] = int(len(set(p.id1) | set(p.id2)))
S["pairs_cores"] = int(p.core.nunique()); S["pairs_edits"] = int(p.transf.nunique())

flags = endpoint_flags(p)
dS = p.ddp_JAK2_JAK1.abs()
S["endpoints"] = {}
for name, mask in flags.items():
    S["endpoints"][name] = round(100 * float(mask.mean()), 3 if name == "strict_flip" else 2)
    S["endpoints"][name + "_n"] = int(mask.sum())
S["r_jak12"] = round(float(np.corrcoef(p.dp_JAK1, p.dp_JAK2)[0, 1]), 3)
for k in (2, 5, 10):
    S[f"within_{k}x_pct"] = round(float((dS < np.log10(k)).mean() * 100), 2)

S["decomposition"] = json.load(open(os.path.join(RES, "recompute_v3.json")))

# edit-level (n>=20), top/bottom
p["cliff"] = flags["ratio10"]
p["abs_ddp"] = p.ddp_JAK2_JAK1.abs()
p["abs_dp"] = p.dp_JAK1.abs()
g = p.groupby("transf").agg(n=("cliff", "size"), k=("cliff", "sum"), rate=("cliff", "mean"),
                            med_abs_ddp=("abs_ddp", "median"), med_abs_dp=("abs_dp", "median"))
g = g[g.n >= 20].sort_values("rate", ascending=False)
S["n_edits_ge20"] = int(len(g))
S["top_edits"] = g.head(6).reset_index().to_dict("records")
S["bottom_edits"] = g.tail(6).reset_index().to_dict("records")
g.reset_index().to_csv(os.path.join(RES, "TableS4_transformations_v3.csv"), index=False, encoding="utf-8-sig")
gc = p.groupby("core").agg(n=("cliff", "size"), k=("cliff", "sum")).query("n>=20")
gc["rate"] = (gc.k / gc.n * 100).round(2)
gc.sort_values("rate", ascending=False).reset_index().to_csv(os.path.join(RES, "TableS3_chemotypes_v3.csv"), index=False, encoding="utf-8-sig")
S["n_cores_ge20"] = int(len(gc))

for name, key in [("H_to_F", "[*:1]F>>[*:1][H]"), ("H_to_Cl", "[*:1]Cl>>[*:1][H]"),
                  ("H_to_CH3", "[*:1]C>>[*:1][H]"), ("H_to_OMe", "[*:1]OC>>[*:1][H]")]:
    s = p[p.transf == key]
    if len(s):
        S[f"scan_{name}"] = dict(n=int(len(s)), rate=round(float((s.ddp_JAK2_JAK1.abs() >= 1).mean() * 100), 2),
                                 med_abs_ddp=round(float(s.ddp_JAK2_JAK1.abs().median()), 2),
                                 med_abs_dp=round(float((s.dp_JAK1.abs().median() + s.dp_JAK2.abs().median()) / 2), 2))

json.dump(S, open(os.path.join(RES, "clean_summary.json"), "w"), indent=2)
print(json.dumps({k: S[k] for k in ("raw_records", "raw_documents", "binned_documents", "binned_records",
                                    "clean_records", "clean_documents", "pairs", "pairs_compounds",
                                    "pairs_cores", "endpoints", "r_jak12", "n_edits_ge20", "n_cores_ge20",
                                    "within_5x_pct")}, indent=2))
