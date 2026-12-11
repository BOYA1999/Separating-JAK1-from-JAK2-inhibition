"""Cross-validate descriptor models with fragment, disjoint-component and within-publication labels."""
import os, json
from functools import lru_cache
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Lipinski, rdMolDescriptors, Descriptors
RDLogger.DisableLog("rdApp.*")
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score, mean_absolute_error
import xgboost as xgb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "results")


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


@lru_cache(maxsize=None)
def frag_desc(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    return dict(ha=sum(1 for a in m.GetAtoms() if a.GetAtomicNum() > 1),
                n_polar=sum(1 for a in m.GetAtoms() if a.GetAtomicNum() in (7, 8, 16)),
                hbd=Lipinski.NumHDonors(m), hba=Lipinski.NumHAcceptors(m),
                charge=sum(a.GetFormalCharge() for a in m.GetAtoms()),
                logp=Crippen.MolLogP(m), tpsa=rdMolDescriptors.CalcTPSA(m))


@lru_cache(maxsize=None)
def core_desc(core_smi):
    m = Chem.MolFromSmiles(core_smi.replace("[*:1]", "C"))
    if m is None:
        return {}
    return dict(c_mw=Descriptors.MolWt(m), c_logp=Crippen.MolLogP(m), c_tpsa=rdMolDescriptors.CalcTPSA(m),
                c_hac=m.GetNumHeavyAtoms(), c_rings=rdMolDescriptors.CalcNumRings(m),
                c_rotb=rdMolDescriptors.CalcNumRotatableBonds(m),
                c_arom=rdMolDescriptors.CalcNumAromaticRings(m),
                c_nN=sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 7),
                c_nO=sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 8))


def main():
    p = pd.read_parquet(os.path.join(PROC, "jak_pairs_clean_dedup.parquet"))
    p = p.dropna(subset=["dp_JAK1", "dp_JAK2"]).copy()
    p["y"] = p.ddp_JAK2_JAK1
    p["y_abs"] = p.y.abs()
    p["cliff"] = (p.y_abs >= 1).astype(int)
    p = p.sort_values(["id1", "id2"], kind="stable")
    p = p.sample(frac=1.0, random_state=0).groupby(["core", "edit"]).head(2)
    p = p.groupby("core").head(25).reset_index(drop=True)
    print(f"rows {len(p)}, cores {p.core.nunique()}, prevalence {p.cliff.mean():.3f}")

    X = p.core.map(core_desc).apply(pd.Series)
    _v = p.transf.str.split(">>", expand=True)
    p["var1"], p["var2"] = _v[0], _v[1]
    d1 = p.var1.map(frag_desc).apply(pd.Series).add_prefix("a_")
    d2 = p.var2.map(frag_desc).apply(pd.Series).add_prefix("b_")
    for base in ["ha", "n_polar", "hbd", "hba", "charge", "logp", "tpsa"]:
        X["d_" + base] = (d2["b_" + base] - d1["a_" + base]).abs()
    X = X.replace([np.inf, -np.inf], 0).fillna(0)

    uf = UF()
    for cid, core in zip(pd.concat([p.id1, p.id2]), pd.concat([p.core, p.core])):
        uf.union("C" + cid, "K" + core)
    p["cc_group"] = [uf.find("K" + c) for c in p.core]
    print("connected components:", p.cc_group.nunique())

    local = pd.read_parquet(os.path.join(PROC, "jak_within_doc_ic50.parquet"))
    same = p[["id1", "id2"]].reset_index(names="sample_row").merge(
        local[["id1", "id2", "doc", "ddp_JAK2_JAK1"]], on=["id1", "id2"], validate="one_to_one")
    same["y_abs"] = same.ddp_JAK2_JAK1.abs()
    same["cliff"] = same.y_abs.ge(1).astype(int)
    same_X = X.iloc[same.sample_row].reset_index(drop=True)

    def cv(p, X, groups, label, n_splits=5):
        gkf = GroupKFold(n_splits=n_splits)
        aucs, aps, maes, bases = [], [], [], []
        for tr, te in gkf.split(X, p.cliff, groups):
            clf = xgb.XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.05,
                                    subsample=0.8, colsample_bytree=0.8, eval_metric="logloss",
                                    n_jobs=8, random_state=0)
            clf.fit(X.iloc[tr], p.cliff.iloc[tr])
            pr = clf.predict_proba(X.iloc[te])[:, 1]
            aucs.append(roc_auc_score(p.cliff.iloc[te], pr) if p.cliff.iloc[te].nunique() > 1 else np.nan)
            aps.append(average_precision_score(p.cliff.iloc[te], pr) if p.cliff.iloc[te].nunique() > 1 else np.nan)
            reg = xgb.XGBRegressor(n_estimators=300, max_depth=4, learning_rate=0.05,
                                   subsample=0.8, colsample_bytree=0.8, n_jobs=8, random_state=0)
            reg.fit(X.iloc[tr], p.y_abs.iloc[tr])
            maes.append(mean_absolute_error(p.y_abs.iloc[te], reg.predict(X.iloc[te])))
            bases.append(mean_absolute_error(p.y_abs.iloc[te], np.full(len(te), p.y_abs.iloc[tr].median())))
        print(f"{label:28s} AUC {np.nanmean(aucs):.3f} [{np.nanmin(aucs):.2f},{np.nanmax(aucs):.2f}]  "
              f"PR-AUC {np.nanmean(aps):.3f}  MAE(regressor) {np.mean(maes):.3f} vs median {np.mean(bases):.3f}")
        return dict(scheme=label, n=len(p), events=int(p.cliff.sum()), groups=int(pd.Series(groups).nunique()), auc=round(float(np.nanmean(aucs)), 3),
                    auc_range=[round(float(np.nanmin(aucs)), 2), round(float(np.nanmax(aucs)), 2)],
                    pr_auc=round(float(np.nanmean(aps)), 3),
                    mae=round(float(np.mean(maes)), 3), mae_baseline=round(float(np.mean(bases)), 3),
                    prevalence=round(float(p.cliff.mean()), 3))

    def overlap(p, X, groups):
        gkf = GroupKFold(n_splits=5)
        same = both = either = tot = common_core = 0
        for tr, te in gkf.split(X, p.cliff, groups):
            comp_tr = set(p.id1.iloc[tr]) | set(p.id2.iloc[tr])
            train_cores = set(p.core.iloc[tr])
            common_core += int(p.core.iloc[te].isin(train_cores).sum())
            pairs_tr = set(zip(p.id1.iloc[tr], p.id2.iloc[tr])) | set(zip(p.id2.iloc[tr], p.id1.iloc[tr]))
            for i in te:
                tot += 1
                a, b = p.id1.iloc[i], p.id2.iloc[i]
                if (a, b) in pairs_tr:
                    same += 1
                if a in comp_tr and b in comp_tr:
                    both += 1
                if a in comp_tr or b in comp_tr:
                    either += 1
        return dict(core=round(100 * common_core / tot, 1), same_pair=round(100 * same / tot, 1), both=round(100 * both / tot, 1),
                    either=round(100 * either / tot, 1))

    same["core"] = p.core.iloc[same.sample_row].to_numpy()
    ov = {"core": overlap(p, X, p.core), "cc": overlap(p, X, p.cc_group), "doc": overlap(same, same_X, same.doc)}
    print("overlap", ov)
    json.dump(ov, open(os.path.join(RES, "model_overlap_clean.json"), "w"), indent=2)

    out = [cv(p, X, p.core, "Constant fragment"),
           cv(p, X, p.cc_group, "Connected component"),
           cv(same, same_X, same.doc, "Publication (within-source IC50)")]
    json.dump(out, open(os.path.join(RES, "model_clean_cv.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
