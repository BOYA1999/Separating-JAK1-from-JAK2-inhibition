"""Undirected matched pairs with a <3-fold and a >=10-fold JAK1/JAK2 preference."""
import numpy as np
import pandas as pd
from jak_endpoints import PROC, RES, SCALE, selectivity_ticks, ticks, write_json

LOG3 = np.log10(3)


def classify(p):
    s1, s2 = selectivity_ticks(p)
    weak_first = np.abs(s1) <= np.abs(s2)
    weak, strong = np.where(weak_first, s1, s2), np.where(weak_first, s2, s1)
    eligible = np.abs(weak) < SCALE * LOG3
    hits = eligible & (np.abs(strong) >= SCALE)
    out = pd.DataFrame(index=p.index)
    out["weak_id"] = np.where(weak_first, p.id1, p.id2)
    out["selective_id"] = np.where(weak_first, p.id2, p.id1)
    loss = np.zeros(len(p), dtype=int)
    changes = {}
    for iso in ("JAK1", "JAK2"):
        a, b = ticks(p[f"p_{iso}_1"]), ticks(p[f"p_{iso}_2"])
        lo, hi = np.where(weak_first, a, b), np.where(weak_first, b, a)
        out["weak_" + iso + "_pChEMBL"] = lo / SCALE
        out["selective_" + iso + "_pChEMBL"] = hi / SCALE
        loss += lo - hi
        changes[iso] = hi - lo
    gain = np.where(strong > 0, changes["JAK2"], changes["JAK1"])
    out["weak_S_JAK2_minus_JAK1"], out["selective_S_JAK2_minus_JAK1"] = weak/SCALE, strong/SCALE
    out["favored_isoform"] = np.where(strong > 0, "JAK2", "JAK1")
    out["mean_potency_loss_weak_minus_selective"] = loss / (2 * SCALE)
    out["favored_target_potency_gain_selective_minus_weak"] = gain / SCALE
    if "source_ids" in p:
        out["qualified_shared_source_ids"] = p.source_ids
        out["qualified_four_endpoint_source"] = p.source_ids.ne("").astype(int)
    if "doc" in p:
        out["document_chembl_id"] = p.doc
    matched = out.loc[hits].copy()
    summary = dict(n_pairs=len(p), n_eligible=int(eligible.sum()), n_transition=int(hits.sum()),
                   eligible_pct=100 * float(eligible.mean()), transition_of_all_pct=100 * float(hits.mean()),
                   transition_of_eligible_pct=100 * float(hits.sum()/eligible.sum()),
                   median_absS_weak_hits=float(np.median(np.abs(weak[hits]))/SCALE),
                   median_absS_selective_hits=float(np.median(np.abs(strong[hits]))/SCALE),
                   median_absS_weak_all_eligible=float(np.median(np.abs(weak[eligible]))/SCALE),
                   median_mean_potency_loss=float(np.median(loss[hits])/(2*SCALE)),
                   n_mean_potency_lower=int((loss[hits]>0).sum()),
                   n_mean_loss_gt_threefold=int((loss[hits] > 2*SCALE*LOG3).sum()),
                   n_favored_target_gain=int((gain[hits]>0).sum()), n_favored_target_equal=int((gain[hits]==0).sum()),
                   n_favored_target_loss=int((gain[hits]<0).sum()), n_prefers_JAK1=int((strong[hits]<0).sum()),
                   n_prefers_JAK2=int((strong[hits]>0).sum()))
    summary["target_profiles"] = {}
    for target, other in (("JAK1", "JAK2"), ("JAK2", "JAK1")):
        preferred = hits & ((strong < 0) if target == "JAK1" else (strong > 0))
        retained = preferred & (changes[target] >= 0)
        summary["target_profiles"][target] = {
            "preferred": int(preferred.sum()),
            "target_higher": int((preferred & (changes[target] > 0)).sum()),
            "target_equal": int((preferred & (changes[target] == 0)).sum()),
            "target_lower": int((preferred & (changes[target] < 0)).sum()),
            "retained": int(retained.sum()),
            "retained_other_weaker": int((retained & (changes[other] < 0)).sum()),
        }
    return matched, summary


def main():
    p = pd.read_parquet(PROC / "jak_pairs_clean_dedup.parquet")
    sources = pd.read_parquet(PROC / "jak_four_endpoint_sources.parquet")
    p = p.merge(sources, on=["id1", "id2"], validate="one_to_one")
    hits, summary = classify(p)
    hits.sort_values(["weak_id","selective_id"]).to_csv(RES / "TableS7_preference_transition.csv", index=False, encoding="utf-8-sig")
    _, summary["common_source_coverage"] = classify(p[p.source_ids.ne("")])
    local = pd.read_parquet(PROC / "jak_within_doc_ic50.parquet")
    local_hits, summary["within_binding_ic50"] = classify(local)
    local_hits.sort_values(["weak_id","selective_id"]).to_csv(RES / "TableS7_within_source_IC50.csv", index=False, encoding="utf-8-sig")
    rows = []
    for cohort, stats in (("Pooled", summary),
                          ("Pooled, common source", summary["common_source_coverage"]),
                          ("Within-publication binding IC50", summary["within_binding_ic50"])):
        for target, counts in stats["target_profiles"].items():
            row = dict(cohort=cohort, target=target, eligible=stats["n_eligible"],
                       either_isoform=stats["n_transition"], **counts)
            for criterion in ("either_isoform", "preferred", "retained", "retained_other_weaker"):
                row[criterion + "_pct_eligible"] = round(100 * row[criterion] / row["eligible"], 4)
            rows.append(row)
    pd.DataFrame(rows).to_csv(RES / "TableS7_target_profiles.csv", index=False, encoding="utf-8-sig")
    write_json("preference_transition.json", summary)
    for s in (summary, summary["common_source_coverage"], summary["within_binding_ic50"]):
        print(s["n_transition"], "/", s["n_eligible"], "eligible in", s["n_pairs"])

if __name__ == "__main__":
    main()
