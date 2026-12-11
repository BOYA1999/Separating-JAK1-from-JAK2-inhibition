"""Repeat fragment and edit summaries with a deterministic largest-constant-fragment assignment."""
from functools import lru_cache
import pandas as pd
from jak_endpoints import read_decompositions
from rdkit import Chem, RDLogger
from jak_endpoints import PROC, RES, pair_key, write_json
RDLogger.DisableLog("rdApp.*")


@lru_cache(maxsize=None)
def heavy_atoms(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Cannot parse fragment {smiles}")
    return mol.GetNumHeavyAtoms()


p = pd.read_parquet(PROC / "jak_pairs_clean_dedup.parquet")
events = {pair_key(a,b):abs(y)>=1 for a,b,y in zip(p.id1,p.id2,p.ddp_JAK2_JAK1)}
d = read_decompositions()
d["key"] = [pair_key(a,b) for a,b in zip(d.id1,d.id2)]
d = d[d.key.isin(events)].copy()
d["event"] = d.key.map(events)
d["heavy_atoms"] = d.core.map(heavy_atoms)
first = d.drop_duplicates("key").set_index("key")
largest = d.sort_values(["heavy_atoms","core","transf"], ascending=[False,True,True], kind="stable").drop_duplicates("key").set_index("key").reindex(first.index)
out = dict(n_pairs=len(first), decompositions=len(d), multiple=int((d.groupby("key").size()>1).sum()),
           larger_core_available=int((first.heavy_atoms<largest.heavy_atoms).sum()))
rows = []
for name,x in (("First enumerated",first),("Largest constant fragment",largest)):
    cores = x.groupby("core").event.agg(n="size",k="sum",rate="mean")
    cores = cores[cores.n>=20]
    edits = x.groupby("transf").event.agg(n="size",k="sum")
    out[name] = dict(cores=len(cores), edits=int((edits.n>=20).sum()), total=len(x), events=int(x.event.sum()),
                     core_n=int(cores.n.sum()),core_events=int(cores.k.sum()),unweighted_pct=100*float(cores.rate.mean()))
    for label,smiles in (("methyl","C"),("fluorine","F"),("chlorine","Cl"),("methoxy","OC")):
        row=edits.loc[f"[*:1]{smiles}>>[*:1][H]"]
        rows.append(dict(assignment=name,edit=label,n=int(row.n),events=int(row.k),rate_pct=100*row.k/row.n))
pd.DataFrame(rows).to_csv(RES/"fragment_assignment_scans.csv",index=False)
write_json("fragment_assignment.json",out)
print(out)
