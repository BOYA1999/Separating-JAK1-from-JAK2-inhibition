"""Measured-neighbour, source-sensitivity and threshold figures from archived inputs.

No confidence interval is attached to parent-level descriptions. Source resampling
retains the original source weights. Raw-nM thresholds use Decimal squared medians
so that an even number of measurements needs no rounded square root.
"""
from decimal import Decimal
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd

from jak_endpoints import ROOT, PROC, RES, SCALE, ENDPOINTS, load_activities, ticks
from source_curation import binding12, curate

BLUE, TEAL, ORANGE, GREY = "#356B91", "#147D78", "#BA613E", "#7B8993"
plt.rcParams.update({"font.family": "Arial", "font.size": 9,
                     "axes.titlesize": 10, "axes.labelsize": 9,
                     "pdf.fonttype": 42, "ps.fonttype": 42,
                     "svg.fonttype": "none", "axes.spines.top": False,
                     "axes.spines.right": False})


def label(ax, letter, title):
    ax.set_title(f"{letter}   {title}", loc="left", weight="bold", pad=12)
    ax.tick_params(labelsize=8)


def save(fig, stem):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(ROOT / "figures" / f"{stem}.{ext}", dpi=450,
                    bbox_inches="tight", pad_inches=.16)
    plt.close(fig)


def parent_figure():
    p = pd.read_csv(RES / "TableS11_parents_pooled.csv")
    q = pd.read_csv(RES / "TableS11_parents_first_document.csv")
    fig, axs = plt.subplots(2, 2, figsize=(9.4, 7.0))
    fig.subplots_adjust(hspace=.52, wspace=.36, bottom=.12)
    ax = axs[0, 0]
    for d, name, color in [(p, "Pooled", BLUE), (q, "First-document IC50", TEAL)]:
        x = np.sort(d.eligible_neighbours)
        ax.step(x, 100*np.arange(1, len(x)+1)/len(x), where="post", color=color,
                label=f"{name} (n = {len(d):,})", lw=1.8)
    ax.set(xscale="log", xlabel="Measured neighbours per starting compound",
           ylabel="Starting compounds at or below x (%)", ylim=(0, 102))
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    label(ax, "a", "Uneven coverage of starting compounds")
    ax = axs[0, 1]
    bounds = [0, .05, .1, .25, .5, 1.0]
    labels = ["0", "(0, 5]", "(5, 10]", "(10, 25]", "(25, 50]", "(50, 100]"]
    freq = []
    for d, name, color, off in [(p, "Pooled", BLUE, -.18), (q, "First document", TEAL, .18)]:
        counts = [int(d.fraction.eq(0).sum())] + [int(((d.fraction > lo) & (d.fraction <= hi)).sum()) for lo, hi in zip(bounds[:-1], bounds[1:])]
        assert sum(counts) == len(d)
        ax.bar(np.arange(6)+off, np.array(counts)/len(d)*100, width=.35, color=color, label=name)
        freq += [dict(cohort=name, bin=b, parents=n, percent=100*n/len(d)) for b, n in zip(labels, counts)]
    ax.set_xticks(range(6), labels, rotation=24, ha="right")
    ax.set(xlabel="Qualifying fraction within a starting compound (%)",
           ylabel="Starting compounds (%)", ylim=(0, 92))
    ax.text(.04, .88, f"Zero qualifying neighbours\n{p.fraction.eq(0).sum():,}/{len(p):,} pooled parents", transform=ax.transAxes, fontsize=8.5)
    label(ax, "b", "Most measured neighbourhoods have no hit")
    ax = axs[1, 0]
    s = p.sort_values(["eligible_neighbours", "compound_id"], ascending=[False, True])
    x = 100*np.arange(1, len(s)+1)/len(s)
    for col, name, color in [("eligible_neighbours", "All measured directions", GREY), ("qualifying_neighbours", "Qualifying directions", TEAL)]:
        ax.plot(np.r_[0, x], np.r_[0, 100*s[col].cumsum()/s[col].sum()], color=color, label=name, lw=1.8)
    ax.plot([0, 100], [0, 100], ls=":", lw=.8, color="#BAC1C5")
    ax.set(xlabel="Starting compounds, most sampled first (%)", ylabel="Cumulative share of directions (%)", xlim=(0, 100), ylim=(0, 102))
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    label(ax, "c", "Coverage and qualifying outcomes concentrate")
    ax = axs[1, 1]
    bins = [(1, 4), (5, 9), (10, 24), (25, 49), (50, np.inf)]
    rows = []
    for lo, hi in bins:
        sub = p.loc[p.eligible_neighbours.between(lo, hi)]
        rows.append(dict(neighbours=f"{lo}-{int(hi)}" if np.isfinite(hi) else "50+", parents=len(sub), equal_parent_pct=float(100*sub.fraction.mean())))
    ax.bar(range(len(rows)), [r["equal_parent_pct"] for r in rows], color=BLUE, width=.6)
    ymax=max(r["equal_parent_pct"] for r in rows)*1.4
    for i, r in enumerate(rows):
        ax.text(i, r["equal_parent_pct"]+.15, f'{r["equal_parent_pct"]:.2f}%\nn = {r["parents"]}', ha="center", fontsize=8)
    ax.set_xticks(range(len(rows)), [r["neighbours"] for r in rows])
    ax.set(xlabel="Measured neighbours per starting compound", ylabel="Mean qualifying fraction per parent (%)", ylim=(0, ymax))
    label(ax, "d", "Equal-parent means by measured coverage")
    fig.text(.075, .025, "Qualifying: <3-fold starting preference, partner with ≥10-fold JAK1 preference and retained JAK1 potency.\nCohorts contain different eligible parents; all panels describe published, measured neighbours.", fontsize=8, color="#47535C")
    save(fig, "fig2_parent_neighbourhoods")
    pd.DataFrame(freq).to_csv(RES/"Figure2_parent_bins.csv", index=False)
    pd.DataFrame(rows).to_csv(RES/"Figure2_coverage_groups.csv", index=False)


def source_figure():
    audit=json.loads((RES/"lead_source_audit.json").read_text())
    profiles=pd.read_csv(RES/"TableS11_profiles.csv").set_index("method")
    source=pd.read_csv(RES/"TableS9_source_blocks.csv").sort_values(["retained", "block"], ascending=[False, True])
    loo=pd.read_csv(RES/"TableS9_leave_one_block_out.csv")
    src=audit["source"]; w=src["weighted"]
    fig, axs=plt.subplots(2,2,figsize=(10,7.2))
    fig.subplots_adjust(wspace=.55,hspace=.50,bottom=.11,left=.10,right=.95)
    ax=axs[0,0]
    values=[52301,40921,40509,38427]
    names=["Initial extract", "Document screen", "Original-table correction", "Repeated-report correction"]
    ax.barh(range(4),values,color=[GREY,BLUE,BLUE,TEAL],height=.55)
    for i,n in enumerate(values):ax.text(n+650,i,f"{n:,}",va="center",fontsize=9)
    ax.set_yticks(range(4),names,fontsize=8);ax.invert_yaxis();ax.set_xlim(0,62000)
    ax.set_xlabel("Retained activity records (four kinases)")
    label(ax,"a","Tracing records through curation")
    ax=axs[0,1]
    specs=[("All pairs, pooled","corrected_pooled"),("IC50 panel, pooled","pooled_inside_panel"),("Same panel, first document","first_document"),("Same panel, last document","last_document"),("Same panel, source weighted",None),("Outside IC50 panel, pooled","pooled_outside_panel")]
    rows=[]
    for i,(name,key) in enumerate(specs):
        k,n=(w["retained"],w["eligible"]) if key is None else (profiles.at[key,"retained"],profiles.at[key,"eligible"])
        rate=100*k/n
        ax.barh(i,rate,color=TEAL if key is None else BLUE,height=.55)
        ax.text(rate+.2,i,f"{rate:.2f}%",va="center",fontsize=9)
        rows.append(dict(rule=name,retained=k,eligible=n,percent=rate))
    ax.set_yticks(range(6),[x[0] for x in specs],fontsize=8);ax.invert_yaxis();ax.set_xlim(0,13.5)
    ax.set_xlabel("Eligible pairs meeting the joint criterion (%)")
    label(ax,"b","Coverage and source choice change the estimate")
    ax=axs[1,0]
    y=100*source.retained.cumsum()/source.retained.sum()
    ax.step(np.r_[0,np.arange(1,len(source)+1)],np.r_[0,y],where="post",color=TEAL,lw=2)
    ax.scatter([2],[y.iloc[1]],color=ORANGE,zorder=4)
    ax.annotate(f"Two sources: {y.iloc[1]:.1f}%",(2,y.iloc[1]),xytext=(25,48),arrowprops={"arrowstyle":"-","color":ORANGE},fontsize=9)
    ax.set(xlabel="Source groups ranked by qualifying weight",ylabel="Cumulative share of qualifying weight (%)",xlim=(0,138),ylim=(0,104))
    label(ax,"c","Qualifying outcomes cluster by source")
    ax=axs[1,1]
    allrate=100*w["retained"]/w["eligible"]
    ranked=loo.assign(change=lambda a:abs(a.percent-allrate)).sort_values("change",ascending=False).head(4)
    lab=["All source groups"]+["Omit "+str(x) for x in ranked.omitted]+["Omit two largest contributors","Omit both illustrated groups"]
    case=json.loads((RES/"independent_series_checks.json").read_text())
    omitted_examples=case["after_omitting_both_illustrated_series"]
    val=[allrate]+list(ranked.percent)+[src["omit_top_two"]["percent"],
        100*omitted_examples["retained"]/omitted_examples["eligible"]]
    for i,v in enumerate(val):
        ax.scatter(v,i,color=TEAL if i==0 else BLUE,s=28,zorder=3)
        ax.annotate(f"{v:.2f}",(v,i),xytext=(5,5 if i==0 else -3),textcoords="offset points",fontsize=8)
    lo,hi=src["bootstrap_ci"]
    ax.plot([lo,hi],[0,0],color=TEAL,lw=1.5)
    ax.axvline(allrate,ls=":",color=GREY,lw=.8)
    ax.set_yticks(range(len(lab)),lab,fontsize=7.5);ax.invert_yaxis();ax.set_xlim(3,16)
    ax.set_xlabel("Joint-criterion frequency (%)")
    label(ax,"d","Sensitivity to the source mix")
    fig.text(.10,.025,"Panel d: interval only for all sources (2.5th–97.5th percentiles, 4,000 source-group resamples).\nOmission points reassign each surviving pair's total weight; source groups can share compounds.",fontsize=8,color="#47535C")
    save(fig,"fig3_source_sensitivity")
    pd.DataFrame(rows).to_csv(RES/"Figure3_source_estimates.csv",index=False)


def oriented(p):
    a,b,c,d=(ticks(p[x]) for x in ENDPOINTS)
    rows=[]
    for x,y,m,n in [(a,b,c,d),(c,d,a,b)]:
        near=abs(x-y)<SCALE*np.log10(3)
        rows.append(pd.DataFrame(dict(gain=(m[near]-x[near])/SCALE,window=(m[near]-n[near])/SCALE)))
    return pd.concat(rows,ignore_index=True)


def raw_squares(local):
    bio=binding12(curate(load_activities()))
    def product(values):
        a=sorted(Decimal(str(x)) for x in values)
        return a[(len(a)-1)//2]*a[len(a)//2]
    med=bio.groupby(["molecule_chembl_id","document_chembl_id","iso"]).standard_value.agg(product).unstack()
    return tuple(med[t].reindex(pd.MultiIndex.from_arrays([local[f"id{s}"],local.doc])).to_numpy() for s in (1,2) for t in ("JAK1","JAK2"))


def threshold_figure():
    pooled=pd.read_parquet(PROC/"jak_pairs_clean_dedup.parquet")
    local=pd.read_parquet(PROC/"jak_within_doc_ic50.parquet")
    a=oriented(pooled);b=oriented(local)
    preferred=a.loc[a.window>=1]
    assert (len(a),len(preferred),int(preferred.gain.ge(0).sum()))==(47462,3225,2307)
    v1,v2,w1,w2=raw_squares(local)
    u=(v1<9*v2)&(v2<9*v1);v=(w1<9*w2)&(w2<9*w1)
    denominator=int((u|v).sum());assert denominator==19405
    ceilings=[10,25,50,100,250];windows=[3,10,25,50,100]
    heat=np.zeros((len(ceilings),len(windows)),dtype=int)
    for i,ceiling in enumerate(ceilings):
        for j,window in enumerate(windows):
            hit=(u&(w2>=window**2*w1)&(w1<=ceiling**2)&(w1<=v1))|(v&(v2>=window**2*v1)&(v1<=ceiling**2)&(v1<=w1))
            heat[i,j]=int(hit.sum())
    raw=(u&(w2>=625*w1)&(w1<=2500)&(w1<=v1))|(v&(v2>=625*v1)&(v1<=2500)&(v1<=w1))
    aa,bb,cc,dd=(ticks(local[x]) for x in ENDPOINTS)
    u0=abs(aa-bb)<SCALE*np.log10(3);v0=abs(cc-dd)<SCALE*np.log10(3)
    rounded=(u0&(cc-dd>=SCALE*np.log10(25))&(cc>=SCALE*(9-np.log10(50)))&(cc>=aa))|(v0&(aa-bb>=SCALE*np.log10(25))&(aa>=SCALE*(9-np.log10(50)))&(aa>=cc))
    assert (int(raw.sum()),int(rounded.sum()),heat[2,2])==(302,313,302)
    matrix=np.array([[int((~raw&~rounded).sum()),int((~raw&rounded).sum())],[int((raw&~rounded).sum()),int((raw&rounded).sum())]])
    fig,axs=plt.subplots(2,2,figsize=(9.7,7.3));fig.subplots_adjust(hspace=.53,wspace=.37,bottom=.12)
    ax=axs[0,0]
    ax.axvspan(preferred.gain.min()-.1,0,color=ORANGE,alpha=.08)
    colors=np.where(preferred.gain>=0,TEAL,ORANGE)
    ax.scatter(preferred.gain,preferred.window,c=colors,s=7,alpha=.28,rasterized=True,edgecolors="none")
    ax.axvline(0,color=GREY,ls="--",lw=1)
    ax.set(xlabel="Change in JAK1 potency (log units)",ylabel="Partner JAK1 preference (log10 fold)",ylim=(.94,preferred.window.max()+.2))
    ax.text(.04,.95,"918 lose\nJAK1 potency",transform=ax.transAxes,va="top",color=ORANGE,fontsize=9)
    ax.text(.65,.95,"2,307 retain\nJAK1 potency",transform=ax.transAxes,va="top",color=TEAL,fontsize=9)
    label(ax,"a","A wider window can accompany a potency loss")
    ax=axs[0,1];curve=[]
    for frame,n,name,color in [(a,32365,"Pooled",BLUE),(b,19247,"First-document IC50",TEAL)]:
        xx=np.arange(0,1.51,.05); yy=np.array([((frame.window>=1)&(frame.gain>=round(x,5))).sum()/n*100 for x in xx])
        ax.plot(xx,yy,color=color,lw=2,label=name)
        curve += [dict(cohort=name,min_gain=round(x,2),percent=y,eligible=n) for x,y in zip(xx,yy)]
    ax.set(xlabel="Required JAK1 improvement (log units)",ylabel="Eligible pairs qualifying (%)",xlim=(0,1.5),ylim=(0,10))
    ax.legend(frameon=False,fontsize=8);label(ax,"b","Yield depends on the retained-potency margin")
    ax=axs[1,0];rates=100*heat/denominator
    im=ax.imshow(rates,cmap="Blues",aspect="auto",vmin=0)
    for i in range(len(ceilings)):
        for j in range(len(windows)):
            ax.text(j,i,f"{rates[i,j]:.2f}",ha="center",va="center",color="white" if rates[i,j]>rates.max()*.55 else "#142D3D",fontsize=9)
    ax.add_patch(plt.Rectangle((1.5,1.5),1,1,fill=False,edgecolor=ORANGE,lw=2))
    ax.set_xticks(range(5),windows);ax.set_yticks(range(5),ceilings)
    ax.set(xlabel="Minimum JAK1/JAK2 preference (fold)",ylabel="Maximum partner JAK1 IC50 (nM)")
    fig.colorbar(im,ax=ax,fraction=.035,pad=.025,label="Eligible pairs qualifying (%)")
    label(ax,"c","Joint biochemical thresholds from raw nM values")
    ax=axs[1,1]
    ax.imshow(matrix,cmap="Greys",norm=LogNorm(vmin=1,vmax=max(matrix.max(),1)))
    for i in range(2):
        for j in range(2):
            ax.text(j,i,f"{matrix[i,j]:,}",ha="center",va="center",fontsize=15,color="white" if matrix[i,j]>1000 else "#183648")
    ax.set_xticks([0,1],["Does not meet","Meets"]);ax.set_yticks([0,1],["Does not meet","Meets"])
    ax.set(xlabel="Profile assessed on recorded pChEMBL grid",ylabel="Profile assessed from raw nM values")
    label(ax,"d","Boundary classifications at 25-fold / 50 nM")
    fig.text(.08,.025,"Panel a: 3,225 JAK1-preferring partners. Panel c: 19,405 raw-nM eligible pairs, with retained JAK1 potency.\nPanel d: the fixed 84,751-pair IC50 panel; 'does not meet' includes ineligible starts. Neither axis is a validation label.",fontsize=8,color="#47535C")
    save(fig,"fig4_threshold_profiles")
    pd.DataFrame(curve).to_csv(RES/"Figure4_gain_curve.csv",index=False)
    pd.DataFrame([dict(max_IC50_nM=c,min_window_fold=w,qualifying=int(heat[i,j]),eligible=denominator,percent=float(rates[i,j])) for i,c in enumerate(ceilings) for j,w in enumerate(windows)]).to_csv(RES/"Figure4_raw_threshold_grid.csv",index=False)
    (RES/"Figure4_precision_agreement.json").write_text(json.dumps(dict(fixed_panel=len(local),raw_eligible=denominator,raw_hits=int(raw.sum()),rounded_hits=int(rounded.sum()),matrix_rows_raw_cols_rounded=matrix.tolist()),indent=2)+"\n")


if __name__=="__main__":
    parent_figure();source_figure();threshold_figure()
    print("Created three multi-panel figures and their numerical source tables.")
