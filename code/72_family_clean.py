"""Compare six isoform pairs under three explicit compound-pair denominators."""
from itertools import combinations

import numpy as np
import pandas as pd
from source_curation import pooled_records
from jak_endpoints import read_decompositions
from scipy.stats import spearmanr
from source_curation import pooled_records
from jak_endpoints import ISO, PROC, RES, SCALE, attach_endpoints, retained_records, selectivity_ticks, wide_ticks, write_json


def family_rows(p, cohort):
    rows = []
    for a, b in combinations(ISO, 2):
        endpoints = [f"p_{iso}_{i}" for iso in (a,b) for i in (1,2)]
        sub = p.dropna(subset=endpoints)
        s1, s2 = selectivity_ticks(sub, a, b)
        changed = np.abs(s2-s1) >= SCALE
        rows.append(dict(cohort=cohort, pair=f"{b}/{a}", n=len(sub), events=int(changed.sum()),
                         ratio10=100*float(changed.mean()), r=sub[f"dp_{a}"].corr(sub[f"dp_{b}"]),
                         median_absS=float((np.median(np.abs(s1))+np.median(np.abs(s2)))/(2*SCALE)),
                         frac_near_zero=100*float(((np.abs(s1)<SCALE/2) & (np.abs(s2)<SCALE/2)).mean())))
    return pd.DataFrame(rows)


main = pd.read_parquet(PROC / "jak_pairs_clean_dedup.parquet")
decomp = read_decompositions()
all_pairs = attach_endpoints(decomp, wide_ticks(pooled_records(retained_records()))).drop_duplicates("ukey")
panel = all_pairs.dropna(subset=[f"p_{iso}_{i}" for iso in ISO for i in (1,2)])
frames = [family_rows(main,"JAK1/JAK2 cohort"), family_rows(all_pairs,"All eligible for each target pair"),
          family_rows(panel,"Common four-isoform panel")]
full = pd.concat(frames, ignore_index=True)
full.to_csv(RES / "family_denominators.csv", index=False)
frames[0].drop(columns=["cohort","events"]).to_csv(RES / "family_clean.csv",index=False)
stats = {s.cohort.iat[0]:dict(spearman=float(spearmanr(s.r,s.ratio10).statistic),
                              descriptive_r2=float(s.r.corr(s.ratio10)**2)) for s in frames}
write_json("family_clean_stats.json",stats)
print(full[["cohort","pair","n","events","ratio10"]].round(3).to_string(index=False))
