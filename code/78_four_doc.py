"""Distinguish a common publication for four eligible records from measurements confined to it."""
import numpy as np
import pandas as pd
from jak_endpoints import (PROC, RES, common_docs, compound_doc_values, endpoint_flags,
                           retained_records, within_publication, write_json)

p = pd.read_parquet(PROC / "jak_pairs_clean_dedup.parquet")
d = retained_records()
sources = common_docs(p, compound_doc_values(d))
source_table = p[["id1", "id2"]].copy()
source_table["source_ids"] = ["|".join(ids) for ids in sources]
source_table.to_parquet(PROC / "jak_four_endpoint_sources.parquet", index=False)
has = source_table.source_ids.ne("").to_numpy()
events = endpoint_flags(p)
out = {"n":len(p), "four_doc_pct":100 * float(has.mean())}
for label, mask in (("with", has), ("without", ~has)):
    out["n_" + label] = int(mask.sum())
    out["events_" + label] = int(events["ratio10"][mask].sum())
    out["rate_" + label] = 100 * float(events["ratio10"][mask].mean())

local = within_publication(p[["id1", "id2"]], d)
local.to_parquet(PROC / "jak_within_doc_ic50.parquet", index=False)
flags = endpoint_flags(local)
local["event"] = flags["ratio10"].astype(int)
out["within_binding_ic50"] = dict(n=len(local), events=int(local.event.sum()), strict=int(flags["strict_flip"].sum()),
                                  docs=int(local.doc.nunique()), rate=100 * float(local.event.mean()),
                                  r=float(local.dp_JAK1.corr(local.dp_JAK2)),
                                  discordant=int((local.event.to_numpy() != events["ratio10"][local.index]).sum()))

# Bootstrap the observed source clusters. Sufficient statistics give the same correlation as concatenating rows.
x, y = local.dp_JAK1, local.dp_JAK2
g = local.assign(n=1, x=x, y=y, xx=x*x, yy=y*y, xy=x*y).groupby("doc")[["n","event","x","y","xx","yy","xy"]].sum()
rng = np.random.default_rng(0)
draws = rng.integers(0, len(g), size=(4000, len(g)))
n, event, sx, sy, xx, yy, xy = g.to_numpy()[draws].sum(axis=1).T
corr = (xy - sx*sy/n) / np.sqrt((xx - sx*sx/n) * (yy - sy*sy/n))
out["within_binding_ic50"].update(r_ci=np.percentile(corr,[2.5,97.5]).tolist(),
                                  rate_ci=np.percentile(100*event/n,[2.5,97.5]).tolist(), replicates=len(draws))
write_json("four_doc.json", out)

# Source-specific audit of all pooled strict flags identified in this extraction.
strict = p.loc[events["strict_flip"], ["id1", "id2", "p_JAK1_1", "p_JAK2_1", "p_JAK1_2", "p_JAK2_2"]].copy()
strict["common_documents"] = source_table.loc[strict.index, "source_ids"]
strict["evidence"] = np.select(
    [strict.common_documents.str.split("|", regex=False).map(lambda ids: "CHEMBL5726986" in ids),
     strict.id1.eq("CHEMBL3919799") | strict.id2.eq("CHEMBL3919799")],
    ["Same-series numerical IC50 values in US20160272632A1", "Compound 94 JAK2 interval in US9346810B2 precludes tenfold JAK2 preference"],
    default="Pooled only; no shared four-endpoint document")
by_iso = d[d.iso.isin(["JAK1","JAK2"])].groupby(["molecule_chembl_id","iso"]).document_chembl_id.agg(lambda x:"|".join(sorted(set(x))))
for i in (1,2):
    for iso in ("JAK1","JAK2"):
        strict[f"source_{iso}_{i}"] = [by_iso.loc[(cid,iso)] for cid in strict[f"id{i}"]]
strict.to_csv(RES / "strict_reversals.csv", index=False, encoding="utf-8-sig")
print(out)
