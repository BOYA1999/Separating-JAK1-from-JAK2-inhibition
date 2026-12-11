"""Clean-data chemotype statistics: ICC, within-scaffold SD, and cliff-rate overdispersion."""
import os, json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")
import statsmodels.formula.api as smf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "results")

p = pd.read_parquet(os.path.join(PROC, "jak_pairs_clean_dedup.parquet"))
w = pd.read_parquet(os.path.join(PROC, "jak_wide.parquet"))
# clean potencies come from the recomputed pair table; rebuild per-compound clean values
comp = {}
for side in ("1", "2"):
    for iso in ("JAK1", "JAK2", "JAK3", "TYK2"):
        col = f"p_{iso}_{side}"
        idc = f"id{side}"
        for cid, v in zip(p[idc], p[col]):
            if v == v:
                comp.setdefault(cid, {})[iso] = v
cw = pd.DataFrame.from_dict(comp, orient="index").reset_index().rename(columns={"index": "molecule_chembl_id"})
cw = cw.merge(w[["molecule_chembl_id", "smiles"]], on="molecule_chembl_id", how="left")
cw = cw.dropna(subset=["smiles", "JAK1", "JAK2"])
cw["mol"] = cw.smiles.map(Chem.MolFromSmiles)
cw = cw[cw.mol.notna()]
cw["scaffold"] = cw.mol.map(lambda m: MurckoScaffold.MurckoScaffoldSmiles(mol=m))
cw["S"] = cw.JAK2 - cw.JAK1
cw["P"] = (cw.JAK1 + cw.JAK2) / 2
print("clean compounds with JAK1+JAK2:", len(cw), "scaffolds:", cw.scaffold.nunique())


def icc(df, col, min_n=5):
    keep = df.scaffold.value_counts()
    sub = df[df.scaffold.isin(keep[keep >= min_n].index)].copy().rename(columns={col: "y"})
    m = smf.mixedlm("y ~ 1", data=sub, groups=sub["scaffold"]).fit(reml=True)
    gv, rv = float(m.cov_re.iloc[0, 0]), float(m.scale)
    return gv / (gv + rv), len(sub), sub.scaffold.nunique()


icc_s, n_s, k_s = icc(cw, "S")
icc_p, _, _ = icc(cw, "P")
print(f"ICC selectivity {icc_s:.3f} (n={n_s}, scaffolds={k_s}); potency {icc_p:.3f}")

g = cw.groupby("scaffold").agg(n=("S", "size"), sdS=("S", "std"), sdP=("P", "std"))
g = g[g.n >= 10]
print(f"within-scaffold SD: selectivity {g.sdS.median():.2f}, potency {g.sdP.median():.2f}, "
      f"ratio {(g.sdS/g.sdP).median():.2f} (scaffolds {len(g)})")

# cliff-rate overdispersion per constant fragment (clean, dedup, ratio10)
p["cliff"] = (p.ddp_JAK2_JAK1.abs() >= 1)
gc = p.groupby("core").agg(n=("cliff", "size"), k=("cliff", "sum"))
gc = gc[gc.n >= 20]
gc["rate"] = gc.k / gc.n
pbar = gc.k.sum() / gc.n.sum()
exp = float(np.sqrt((pbar * (1 - pbar) / gc.n).mean()))
print(f"cores n>=20: {len(gc)}; mean cliff {pbar*100:.2f}%; observed SD {gc.rate.std():.3f}; "
      f"expected {exp:.3f}; ratio {gc.rate.std()/exp:.2f}; zero-rate {100*(gc.rate==0).mean():.0f}%")

out = dict(n_compounds=int(len(cw)), n_scaffolds=int(cw.scaffold.nunique()),
           icc_selectivity=round(icc_s, 3), icc_potency=round(icc_p, 3),
           n_subset=int(n_s), n_scaffolds_subset=int(k_s),
           sd_selectivity=round(float(g.sdS.median()), 2), sd_potency=round(float(g.sdP.median()), 2),
           sd_ratio=round(float((g.sdS / g.sdP).median()), 2), n_scaffolds_sd=int(len(g)),
           overdispersion=dict(n_cores=int(len(gc)), mean_pct=round(float(pbar * 100), 2),
                               obs_sd=round(float(gc.rate.std()), 3), exp_sd=round(float(exp), 3),
                               ratio=round(float(gc.rate.std() / exp), 2),
                               zero_pct=round(float(100 * (gc.rate == 0).mean()), 0)))
json.dump(out, open(os.path.join(RES, "clean_chemotype_stats.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
