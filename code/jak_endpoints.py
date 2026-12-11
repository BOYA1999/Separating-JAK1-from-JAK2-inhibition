"""Eligibility, exact pChEMBL units and source attribution for the four human JAK targets."""
from itertools import combinations
from pathlib import Path
import json

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
RAW = ROOT / "data" / "raw" / "chembl"
RES = ROOT / "results"
JAK = {"CHEMBL2835": "JAK1", "CHEMBL2971": "JAK2", "CHEMBL2148": "JAK3", "CHEMBL3553": "TYK2"}
ISO = list(JAK.values())
SCALE = 200  # median of observations reported to 0.01 log unit
MIDPOINTS = {0.055, 0.55, 5.5, 55, 550, 5500, 55000}
ENDPOINTS = [f"p_{iso}_{side}" for side in (1, 2) for iso in ("JAK1", "JAK2")]


def write_json(name, values):
    (RES / name).write_text(json.dumps(values, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_activities():
    parts = []
    for target in JAK:
        x = pd.read_csv(RAW / f"{target}_IC50-Ki-Kd_nM.csv", dtype={"pchembl_value": "string"})
        if not x.target_chembl_id.eq(target).all():
            raise ValueError(f"Unexpected target in {target} cache")
        parts.append(x)
    d = pd.concat(parts, ignore_index=True)
    d["standard_value"] = pd.to_numeric(d.standard_value, errors="coerce")
    p = pd.to_numeric(d.pchembl_value, errors="coerce")
    valid = (p.between(3, 12) & d.standard_value.gt(0) & d.standard_value.lt(1e6)
             & d.standard_type.isin(["IC50", "Ki", "Kd"])
             & d.molecule_chembl_id.notna() & d.document_chembl_id.notna())
    d = d.loc[valid].copy()
    # Validate the published resolution before conversion. Never round a new input onto this grid.
    from decimal import Decimal
    hundredths = d.pchembl_value.map(lambda s: Decimal(s) * 100)
    if not hundredths.map(lambda q: q == q.to_integral_value()).all():
        raise ValueError("Input precision changed: revise the endpoint grid.")
    d["p100"] = hundredths.astype(int)
    d["iso"] = d.target_chembl_id.map(JAK)
    return d


def document_stats(d):
    g = d.groupby("document_chembl_id").agg(n=("standard_value", "size"), k=("standard_value", "nunique"),
                                             vmin=("standard_value", "min"), vmax=("standard_value", "max"))
    flag = g.loc[(g.n >= 30) & (g.k <= 12)].copy()
    values = d[d.document_chembl_id.isin(flag.index)].groupby("document_chembl_id").standard_value
    flag["midpoints_only"] = values.apply(lambda v: set(v) <= MIDPOINTS)
    flag["distinct_values_nM"] = values.apply(lambda v: "|".join(f"{z:g}" for z in sorted(set(v))))
    return flag


def retained_records():
    from source_curation import curate
    return curate(load_activities())


def median_ticks(d, groups):
    return (d.groupby(groups).p100.median() * 2).astype("int64")


def wide_ticks(d):
    return median_ticks(d, ["molecule_chembl_id", "iso"]).unstack().reindex(columns=ISO)


def read_decompositions():
    columns = ["smiles1", "smiles2", "id1", "id2", "transf", "core"]
    # mmpdb index --out csv.gz emits six tab-delimited fields with no header.
    d = pd.read_csv(ROOT / "data" / "mmp" / "jak.csv.gz", sep="\t", header=None, names=columns,
                    usecols=["id1", "id2", "transf", "core"])
    ends = d.transf.str.split(">>", n=1, expand=True)
    d["edit"] = [">>".join(sorted((a, b))) for a, b in zip(ends[0], ends[1])]
    return d


def pair_key(a, b):
    return (a, b) if a <= b else (b, a)


def attach_endpoints(pairs, wide):
    p = pairs.copy()
    changes = {}
    for iso in ISO:
        left, right = p.id1.map(wide[iso]), p.id2.map(wide[iso])
        changes[iso] = right - left  # integer ticks, with NaN for unavailable endpoints
        p[f"p_{iso}_1"], p[f"p_{iso}_2"] = left / SCALE, right / SCALE
        p[f"dp_{iso}"] = changes[iso] / SCALE
    for a, b in combinations(ISO, 2):
        p[f"ddp_{b}_{a}"] = (changes[b] - changes[a]) / SCALE
    p["ukey"] = [pair_key(a, b) for a, b in zip(p.id1, p.id2)]
    return p


def ticks(values):
    scaled = np.asarray(values, dtype=float) * SCALE
    if not np.isfinite(scaled).all() or not np.allclose(scaled, np.rint(scaled), rtol=0, atol=1e-9):
        raise ValueError("Expected complete endpoint medians on the 0.005 log grid")
    return np.rint(scaled).astype(np.int32)


def selectivity_ticks(p, first="JAK1", second="JAK2"):
    return tuple(ticks(p[f"p_{second}_{i}"]) - ticks(p[f"p_{first}_{i}"]) for i in (1, 2))


def endpoint_flags(p):
    a, b = selectivity_ticks(p)
    change = np.abs(b - a) >= SCALE
    sign = a * b < 0
    strict = ((a <= -SCALE) & (b >= SCALE)) | ((b <= -SCALE) & (a >= SCALE))
    return dict(ratio10=change, sign=sign, ratio10_and_sign=change & sign, strict_flip=strict)


def compound_doc_values(d):
    """Rows indexed by compound, document, with both target medians in exact ticks."""
    both = d[d.iso.isin(["JAK1", "JAK2"])]
    return median_ticks(both, ["molecule_chembl_id", "document_chembl_id", "iso"]).unstack().dropna()


def common_docs(p, wide_doc):
    by_compound = {}
    for cid, doc in wide_doc.index:
        by_compound.setdefault(cid, set()).add(doc)
    empty = frozenset()
    return [sorted(by_compound.get(a, empty) & by_compound.get(b, empty)) for a, b in zip(p.id1, p.id2)]


def within_publication(p, d):
    """Choose the first eligible document ID; calculate four B-assay IC50 values exclusively there."""
    values = compound_doc_values(d[(d.assay_type == "B") & (d.standard_type == "IC50")])
    doc = [ids[0] if ids else None for ids in common_docs(p, values)]
    selected = p.assign(doc=doc).dropna(subset=["doc"]).copy()
    for side in (1, 2):
        keys = pd.MultiIndex.from_arrays([selected[f"id{side}"], selected.doc])
        for iso in ("JAK1", "JAK2"):
            selected[f"p_{iso}_{side}"] = values[iso].reindex(keys).to_numpy() / SCALE
    for iso in ("JAK1", "JAK2"):
        delta = ticks(selected[f"p_{iso}_2"]) - ticks(selected[f"p_{iso}_1"])
        selected[f"dp_{iso}"] = delta / SCALE
    a, b = selectivity_ticks(selected)
    selected["ddp_JAK2_JAK1"] = (b - a) / SCALE
    return selected
