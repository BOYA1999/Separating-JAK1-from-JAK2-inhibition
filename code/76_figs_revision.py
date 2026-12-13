"""Regenerate main Figures 5–6 and Supporting Figures S1–S3 (legacy filenames)."""
import os, json
from source_curation import pooled_records
from jak_endpoints import load_activities, retained_records, wide_ticks, SCALE, write_json
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from rdkit import Chem, RDLogger
from Bio.PDB import PDBParser
RDLogger.DisableLog("rdApp.*")

mpl.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.8,
                     "xtick.major.width": 0.8, "ytick.major.width": 0.8})
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
RAW = os.path.join(ROOT, "data", "raw", "chembl")
REC = os.path.join(ROOT, "data", "raw", "pdb", "receptors")

S = json.load(open(os.path.join(RES, "clean_summary.json")))
FAM = pd.read_csv(os.path.join(RES, "family_clean.csv"))
CHEM = json.load(open(os.path.join(RES, "clean_chemotype_stats.json")))
CV = json.load(open(os.path.join(RES, "model_clean_cv.json")))
OV = json.load(open(os.path.join(RES, "model_overlap_clean.json")))
p = pd.read_parquet(os.path.join(PROC, "jak_pairs_clean_dedup.parquet"))

# ---------------- Figure 1 ----------------
raw = load_activities()

fig = plt.figure(figsize=(7.2, 2.9))
gs = GridSpec(1, 2, figure=fig, wspace=0.30, width_ratios=[1.5, 1])
ax = fig.add_subplot(gs[0, 0])
lv = np.log10(raw.standard_value.dropna())
ax.hist(lv, bins=np.arange(np.floor(lv.min()), np.ceil(lv.max()) + 0.051, 0.05), color="#8d99ae", edgecolor="none")
for v, lab in [(0.55, ""), (5.5, ""), (55, "55"), (550, "550"), (5500, "5,500")]:
    ax.axvline(np.log10(v), ls="--", lw=0.7, c="#d1495b")
    if lab:
        ax.text(np.log10(v), ax.get_ylim()[1] * 0.92, lab, rotation=90, ha="right", va="top",
                fontsize=6, color="#d1495b")
ax.set_xlabel("log$_{10}$ standard potency (nM)")
ax.set_ylabel("Records")
ax.set_title("a  Potency records for four JAK targets", loc="left", fontweight="bold", fontsize=9)

ax = fig.add_subplot(gs[0, 1])
dec = S["decomposition"]
vals = [dec["raw_unique_rate"], dec["dropped_rate"], dec["clean_rate"]]
labs = ["raw\n(%s pairs)" % format(dec["raw_unique_pairs"], ","),
        "dropped on\ncuration (%s)" % format(dec["dropped_pairs"], ","),
        "clean\n(%s pairs)" % format(dec["common_pairs"], ",")]
ax.bar(range(3), vals, color=["#8d99ae", "#e8a0a8", "#2f6f9f"], width=0.62)
for i, v in enumerate(vals):
    ax.text(i, v + 0.6, f"{v:.2f}%", ha="center", fontsize=7.5)
ax.set_xticks(range(3)); ax.set_xticklabels(labs, fontsize=6)
ax.set_ylabel("Pairs with 10-fold ratio change (%)")
ax.set_ylim(0, 46)
ax.set_title("b  Tenfold changes by cohort", loc="left", fontweight="bold", fontsize=9)
fig.savefig(os.path.join(FIG, "fig1_binned.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig1_binned.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------- Figure 2 ----------------
fig = plt.figure(figsize=(7.4, 5.3))
gs = GridSpec(2, 3, figure=fig, hspace=0.50, wspace=0.62)
ax = fig.add_subplot(gs[0, 0])
sub = p.dropna(subset=["dp_JAK1", "dp_JAK2"])
hb = ax.hexbin(sub.dp_JAK1, sub.dp_JAK2, gridsize=50, extent=(-3, 3, -3, 3), cmap="magma_r",
               bins="log", mincnt=1, linewidths=0)
ax.plot([-3, 3], [-3, 3], ls="--", lw=0.8, c="#2f6f9f")
ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
ax.set_xlabel(r"$\Delta$p JAK1"); ax.set_ylabel(r"$\Delta$p JAK2")
r = float(np.corrcoef(sub.dp_JAK1, sub.dp_JAK2)[0, 1])
ax.text(0.04, 0.86, f"r = {r:.3f}\nn = {len(sub):,}", transform=ax.transAxes, fontsize=6.8)
cb = fig.colorbar(hb, ax=ax, fraction=0.046, pad=0.02); cb.ax.set_title("Pairs", fontsize=5, pad=3)
cb.ax.tick_params(labelsize=5.5)
ax.set_title("a  Coupled potency changes", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 1])
q = p.dropna(subset=["p_JAK1_1", "p_JAK2_1", "p_JAK1_2", "p_JAK2_2"])
dS = q.ddp_JAK2_JAK1.abs()
xs = np.arange(1, 21) / 10
frac = [(dS < t).mean() * 100 for t in xs]
ax.plot(xs, frac, color="#2f6f9f", lw=1.4)
for t in (1.0, 2.0):
    y = (dS < t).mean() * 100
    ax.plot([t], [y], "o", ms=4, color="#d1495b")
    ax.text(t, y - 9, f"{y:.2f}%", ha=("right" if t == 2 else "center"), fontsize=6.5, color="#d1495b")
ax.set_ylim(0, 105); ax.set_xlabel(r"|$\Delta$S| threshold"); ax.set_ylabel("Pairs within threshold (%)")
ax.set_title("b  Distribution of ratio changes", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 2])
e = S["endpoints"]
labs = ["Ratio\n10-fold", "Sign\nchange", "Both", "Strict\nreversal"]
vals = [e["ratio10"], e["sign"], e["ratio10_and_sign"], e["strict_flip"]]
bars = ax.bar(range(4), vals, color=["#d1495b", "#8d99ae", "#b07aa1", "#2f6f9f"], width=0.6)
for i, v in enumerate(vals):
    ax.text(i, v + 0.12, (f"{v:.3f}%" if i == 3 else f"{v:.2f}%"), ha="center", fontsize=6.5)
ax.set_xticks(range(4)); ax.set_xticklabels(labs, fontsize=6)
ax.set_ylabel("Pairs (%)"); ax.set_ylim(0, max(vals)+1.1)
ax.set_title("c  Endpoints", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[1, 0])
f = FAM.sort_values("ratio10")
ax.barh(range(len(f)), f.ratio10, color="#d1495b", height=0.62)
ax.set_yticks(range(len(f))); ax.set_yticklabels(f.pair, fontsize=6)
for i, v in enumerate(f.ratio10):
    ax.text(v + 0.2, i, f"{v:.1f}%", va="center", fontsize=6)
ax.set_xlim(0, 15); ax.set_xlabel("Ratio change ≥10-fold (%)")
ax.set_title("d  Rates in the JAK1/JAK2 cohort", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[1, 1])
ax.scatter(FAM.r, FAM.ratio10, s=30, c="#4c4c4c", zorder=3)
z = np.polyfit(FAM.r, FAM.ratio10, 1)
xs = np.linspace(FAM.r.min() - 0.01, FAM.r.max() + 0.01, 50)
ax.plot(xs, np.polyval(z, xs), "--", lw=0.9, c="#d1495b")
for _, row in FAM.iterrows():
    offsets={"TYK2/JAK1":(0,-12),"TYK2/JAK2":(4,8)}
    offset=offsets.get(row.pair,((-3 if row.r > 0.86 else 3),3))
    ax.annotate(row.pair, (row.r, row.ratio10), textcoords="offset points", xytext=offset,
                ha=("right" if row.r > 0.86 else "left"), fontsize=5.5)
ax.set_xlabel("Coupling r ($\\Delta$p)"); ax.set_ylabel("Ratio change (%)")
ax.text(0.03, 0.10, f"Spearman ρ = {FAM.r.corr(FAM.ratio10,method='spearman'):.2f}", transform=ax.transAxes, fontsize=6)
ax.set_title("e  Family trend", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[1, 2])
cors = []
for k, g in p.dropna(subset=["dp_JAK1", "dp_JAK2"]).groupby("core"):
    if len(g) >= 20 and g.dp_JAK1.std() > 0 and g.dp_JAK2.std() > 0:
        cors.append(np.corrcoef(g.dp_JAK1, g.dp_JAK2)[0, 1])
cors = np.array(cors)
ax.hist(cors, bins=np.arange(-1, 1.05, 0.05), color="#7a8fa6", edgecolor="none")
ax.axvline(np.median(cors), ls="--", lw=0.8, c="#d1495b")
ax.set_xlabel("Per-fragment r"); ax.set_ylabel("Fragments")
ax.text(0.03, 0.74, f"median {np.median(cors):.2f}\n{len(cors)} fragments", transform=ax.transAxes, fontsize=6.3)
ax.set_title("f  Within-series consistency", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig2_coupling.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig2_coupling.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------- Figure 3 ----------------
fig = plt.figure(figsize=(7.2, 2.7))
gs = GridSpec(1, 3, figure=fig, wspace=0.42)
ax = fig.add_subplot(gs[0, 0])
vals = [CHEM["icc_selectivity"], CHEM["icc_potency"]]
ax.bar([0, 1], vals, color=["#d1495b", "#2f6f9f"], width=0.55)
for i, v in enumerate(vals):
    ax.text(i, v / 2, f"{v:.2f}", ha="center", va="center", color="w", fontsize=9, fontweight="bold")
ax.set_xticks([0, 1]); ax.set_xticklabels(["Selectivity", "Potency"])
ax.set_ylim(0, 1); ax.set_ylabel("ICC (scaffold)")
ax.set_title("a  Scaffold-level variance", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 1])
w = pd.read_parquet(os.path.join(PROC, "jak_wide.parquet"))
# recompute per-scaffold SD on clean compounds
comp = {}
for side in ("1", "2"):
    for iso in ("JAK1", "JAK2"):
        for cid, v in zip(p[f"id{side}"], p[f"p_{iso}_{side}"]):
            if v == v:
                comp.setdefault(cid, {})[iso] = v
cw = pd.DataFrame.from_dict(comp, orient="index").reset_index().rename(columns={"index": "molecule_chembl_id"})
cw = cw.dropna(subset=["JAK1", "JAK2"])
cw = cw.merge(w[["molecule_chembl_id", "smiles"]], on="molecule_chembl_id", how="left").dropna(subset=["smiles"])
cw["mol"] = cw.smiles.map(Chem.MolFromSmiles)
cw = cw[cw.mol.notna()]
from rdkit.Chem.Scaffolds import MurckoScaffold
cw["scaffold"] = cw.mol.map(lambda m: MurckoScaffold.MurckoScaffoldSmiles(mol=m))
cw["S"] = cw.JAK2 - cw.JAK1; cw["P"] = (cw.JAK1 + cw.JAK2) / 2
g = cw.groupby("scaffold").agg(n=("S", "size"), sdS=("S", "std"), sdP=("P", "std"))
g = g[g.n >= 10]
ax.scatter(g.sdP, g.sdS, s=np.clip(g.n / 6, 4, 60), alpha=0.55, c="#7a8fa6", edgecolor="none")
ax.plot([0, 1.2], [0, 1.2], ls="--", lw=0.8, c="#888888")
ax.plot([0, 1.2], [0, 1.2 * CHEM["sd_ratio"]], ls=":", lw=1.0, c="#d1495b")
ax.set_xlim(0, 1.2); ax.set_ylim(0, 1.2)
ax.set_xlabel("Within-scaffold SD of potency"); ax.set_ylabel("Within-scaffold SD of selectivity")
ax.text(1.15, 0.09, f"Median SD ratio {CHEM['sd_ratio']:.2f}", ha="right", color="#d1495b", fontsize=6.5)
ax.set_title("b  Within-scaffold dispersion", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 2])
gc = p.assign(cliff=p.ddp_JAK2_JAK1.abs() >= 1).groupby("core").agg(n=("cliff", "size"), k=("cliff", "sum"))
gc = gc[gc.n >= 20]; gc["rate"] = gc.k / gc.n * 100
ax.hist(gc.rate, bins=np.arange(0, 106, 5), color="#d1495b", edgecolor="none")
ax.set_xlabel("Chemotype ratio-change rate (%)"); ax.set_ylabel("Constant fragments")
ax.text(0.33, 0.72, f"{(gc.rate==0).mean()*100:.0f}% with zero\noverdispersion {CHEM['overdispersion']['ratio']:.1f}×",
        transform=ax.transAxes, fontsize=6.5)
ax.set_title("c  Variation across fragments", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig3_chemotype.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig3_chemotype.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------- Figure 4 ----------------
fig = plt.figure(figsize=(7.2, 2.9))
gs = GridSpec(1, 2, figure=fig, wspace=0.32)
ax = fig.add_subplot(gs[0, 0])
schemes = ["Constant\nfragment", "Connected\ncomponent", "Source\npublication"]
keys = ["core", "cc", "doc"]
x = np.arange(3)
wid = 0.26
for j, (metric, lab, col) in enumerate([("both", "both endpoints seen", "#d1495b"),
                                        ("either", "either endpoint seen", "#e8a0a8")]):
    vals = [OV[k][metric] for k in keys]
    ax.bar(x + (j - 0.5) * wid, vals, width=wid, color=col, label=lab)
    for xi, v in zip(x + (j - 0.5) * wid, vals):
        if v < 1:
            ax.text(xi + (j - 0.5) * wid, 1.5, f"{v:g}", ha="center", va="bottom", fontsize=6)
ax.set_xticks(x); ax.set_xticklabels(schemes, fontsize=6.5)
ax.set_ylabel("Test rows with overlap (%)"); ax.set_ylim(0, 100)
ax.legend(fontsize=5.8, frameon=False, loc="upper right")
ax.set_title("a  Compound overlap between folds", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 1])
auc = [c["auc"] for c in CV]
pr = [c["pr_auc"] for c in CV]
x = np.arange(3)
ax.bar(x - 0.18, auc, width=0.34, color="#2f6f9f", label="AUC")
ax.bar(x + 0.18, pr, width=0.34, color="#8d99ae", label="Average precision")
for i, (a, q) in enumerate(zip(auc, pr)):
    ax.text(i - 0.18, a + 0.02, f"{a:.2f}", ha="center", fontsize=6)
    ax.text(i + 0.18, q + 0.02, f"{q:.2f}", ha="center", fontsize=6)
ax.axhline(0.5, ls="--", lw=0.7, c="#888888")
ax.set_xticks(x); ax.set_xticklabels(schemes, fontsize=6.5)
ax.set_ylim(0, 0.9); ax.set_ylabel("Value")
ax.legend(fontsize=6, frameon=False, loc="upper right")
ax.set_title("b  Grouped cross-validation", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig4_leakage.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig4_leakage.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------- Figure 5 ----------------
d = pd.read_parquet(os.path.join(PROC, "jak_crystal_divcontacts.parquet"))
lig = pd.read_parquet(os.path.join(PROC, "jak_pdb_ligands.parquet"))
titles = lig.drop_duplicates("entry").set_index("entry")["title"].to_dict()
d["title"] = d.entry.map(titles)
d = d[~d.title.fillna("").str.contains("JH2|pseudokinase", case=False, regex=True)].copy()
# Use the archived structure-to-compound mapping and the same retained potency records as the main analysis.
mapping = pd.read_parquet(os.path.join(PROC, "jak_crystal_chembl.parquet"))[["entry","comp_id","molecule_chembl_id"]].drop_duplicates()
if mapping.groupby(["entry","comp_id"]).molecule_chembl_id.nunique().max() > 1:
    raise ValueError("Ambiguous structure-to-compound mapping")
d = d.merge(mapping.dropna(subset=["molecule_chembl_id"]).drop_duplicates(["entry","comp_id"]),
            on=["entry","comp_id"], how="left", validate="one_to_one")
potencies = wide_ticks(pooled_records(retained_records()))
d["S"] = (d.molecule_chembl_id.map(potencies.JAK2) - d.molecule_chembl_id.map(potencies.JAK1)) / SCALE
measured = d.dropna(subset=["S"])
unique = measured.groupby("ik")[["n_div","S"]].mean()
struct = dict(records=len(d), ligands=d.ik.nunique(), records_with_S=len(measured), ligands_with_S=len(unique),
              rho_records=measured.n_div.corr(measured.S,method="spearman"),
              rho_ligands=unique.n_div.corr(unique.S,method="spearman"),
              two_or_three=int(d.n_div.isin([2,3]).sum()),
              contact_counts={str(n):int(d.div_labels.fillna("").str.contains(str(n),regex=False).sum())
                              for n in [958,883,888,1009,961,966,891,885,965]})
write_json("structure_curated.json",struct)
DIV = {958: ("F", "Y"), 883: ("E", "K"), 888: ("K", "S"), 1009: ("V", "I"),
       961: ("S", "Y"), 966: ("E", "D"), 891: ("L", "M"), 885: ("H", "N"), 965: ("K", "R")}

fig = plt.figure(figsize=(7.4, 5.2))
gs = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.32)
ax = fig.add_subplot(gs[0, 0])
st = PDBParser(QUIET=True).get_structure("j", os.path.join(REC, "6N7A.pdb"))
res = {r.id[1]: r for r in st[0]["A"] if r.id[0] == " "}
xyz = []
for ln in open(os.path.join(REC, "6N7A.pdb"), encoding="utf-8", errors="replace"):
    if ln.startswith("HETATM") and ln[21] == "A" and ln[17:20].strip() == "KEV":
        xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
xyz = np.array(xyz)
pocket = [n for n in sorted(res) if np.min(np.linalg.norm(xyz - res[n]["CA"].coord[None, :], axis=1)) <= 11]
ca = np.array([res[n]["CA"].coord for n in pocket]); ctr = ca.mean(0)
_, _, Vt = np.linalg.svd(ca - ctr, full_matrices=False)
p2 = lambda v: (np.atleast_2d(v) - ctr) @ Vt[:2].T
for a, b in zip(pocket[:-1], pocket[1:]):
    if b - a <= 3:
        u, w = p2(res[a]["CA"].coord)[0], p2(res[b]["CA"].coord)[0]
        ax.plot([u[0], w[0]], [u[1], w[1]], color="#c8c8c8", lw=0.9, zorder=1)
ax.scatter(*p2(ca).T, s=6, color="#8d99ae", zorder=2)
for i in range(len(xyz)):
    for j in range(i + 1, len(xyz)):
        if np.linalg.norm(xyz[i] - xyz[j]) < 1.75:
            u, w = p2(xyz[i])[0], p2(xyz[j])[0]
            ax.plot([u[0], w[0]], [u[1], w[1]], color="#2f6f9f", lw=1.6, zorder=4)
for n, (j1, j2) in DIV.items():
    atoms = [res[n]["CA"]]
    for nm in ("CB", "CG", "CD", "CE", "CZ", "NZ", "OG", "OH", "SG"):
        if nm in res[n]:
            atoms.append(res[n][nm])
        if len(atoms) >= 4:
            break
    pts = p2(np.array([a.coord for a in atoms]))
    ax.plot(pts[:, 0], pts[:, 1], color="#d1495b", lw=1.6, zorder=6)
    if n in (958, 883, 888, 966, 961):
        ax.text(pts[-1, 0] + 0.3, pts[-1, 1] + 0.2, f"{n}{j1}$\\rightarrow${j2}", fontsize=5.4, color="#a52a3a")
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values():
    s.set_visible(False)
ax.set_title("a  JAK1 JH1 pocket", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[0, 1])
labs, fr = [], []
for n, (j1, j2) in sorted(DIV.items(), key=lambda kv: kv[0]):
    has = d.div_labels.fillna("").str.contains(str(n), regex=False)
    labs.append(f"{n}{j1}$\\rightarrow${j2}"); fr.append(has.mean() * 100)
order = np.argsort(fr)
ax.barh(range(len(order)), [fr[i] for i in order], color="#d1495b", height=0.65)
ax.set_yticks(range(len(order))); ax.set_yticklabels([labs[i] for i in order], fontsize=6)
ax.set_xlabel("JH1 ligand records contacting (%)"); ax.set_xlim(0, 108)
ax.set_title("b  Divergent-position contacts", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[1, 0])
vc = d.n_div.value_counts().sort_index()
ax.bar(vc.index, vc.values, color="#7a8fa6", width=0.65)
for x0, y0 in zip(vc.index, vc.values):
    ax.text(x0, y0 + 0.6, f"{y0}", ha="center", fontsize=6)
ax.set_ylim(0, 37); ax.set_xlabel("Divergent positions contacted"); ax.set_ylabel("JH1 ligand records")
ax.set_title("c  Contacts per structure", loc="left", fontweight="bold", fontsize=8.5)

ax = fig.add_subplot(gs[1, 1])
dd = d.dropna(subset=["S"])
ax.scatter(dd.n_div + np.random.default_rng(0).uniform(-0.15, 0.15, len(dd)), dd.S, s=13, alpha=0.6, c="#2f6f9f", edgecolor="none")
ax.axhline(0, lw=0.6, c="#888888")
rho = dd[["n_div", "S"]].corr(method="spearman").iloc[0, 1]
ax.set_xlabel("Divergent positions contacted"); ax.set_ylabel("JAK2 $-$ JAK1 (log units)")
ax.set_ylim(-5, 3.5); ax.text(0.04, 0.92, f"Spearman ρ = {rho:.2f}, n = {len(dd)}", transform=ax.transAxes, fontsize=6.5)
ax.set_title("d  Contact count does not track selectivity", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig5_structure.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig5_structure.pdf"), bbox_inches="tight")
print("saved Figures 2–3 and S1–S3")
