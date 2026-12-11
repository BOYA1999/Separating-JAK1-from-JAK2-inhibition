"""Draw a graphical abstract with RDKit and Matplotlib from original assay values."""
import importlib.util
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import pandas as pd

from jak_endpoints import ROOT, RES


def main():
    path=ROOT/"code/84_lead_optimization_figure.py"
    spec=importlib.util.spec_from_file_location("original_example",path)
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    examples=pd.read_csv(ROOT/"data/raw/source_tables/US20160272632A1_examples.csv")
    values=examples.set_index("example")
    stats=json.loads((RES/"lead_source_audit.json").read_text())["lead_units"]["pooled"]
    plt.rcParams.update({"font.family":"Arial","font.size":10,"pdf.fonttype":42,"svg.fonttype":"none"})
    fig=plt.figure(figsize=(8.8,4.4),facecolor="white")
    fig.text(.04,.94,"A wider JAK1 window can cost JAK1 potency",fontsize=16,weight="bold",color="#193849")
    fig.text(.04,.881,"Compare both kinase activities when optimising a starting lead",fontsize=10.5,color="#4B6069")
    ax=fig.add_axes([.025,.34,.37,.41]);ax.imshow(helper.scaffold(examples));ax.axis("off")
    fig.text(.04,.77,"Shared scaffold",fontsize=10,weight="bold",color="#193849")
    fig.text(.065,.305,"Starting compound 2-1: R = ethyl",fontsize=10.5,weight="bold",color="#193849")
    start=values.loc["2-1"]
    fig.text(.065,.257,f"JAK1  {start.jak1_ic50_nM:g} nM     JAK2  {start.jak2_ic50_nM:g} nM",fontsize=10)
    fig.text(.065,.211,f"JAK1 window  {start.jak2_ic50_nM/start.jak1_ic50_nM:.2f}×",fontsize=10,color="#536571")
    for example,y,color,bg,verdict in [("2-5",.535,"#147D78","#EEF7F5","JAK1 potency improves"),("2-3",.245,"#AE593D","#FCF2EC","JAK1 potency decreases")]:
        row=values.loc[example]
        fig.add_artist(FancyBboxPatch((.54,y),.42,.25,boxstyle="round,pad=.012,rounding_size=.015",facecolor=bg,edgecolor=color,linewidth=1,transform=fig.transFigure))
        name="methyl" if example=="2-5" else "cyclobutyl"
        fig.text(.56,y+.195,f"R = {name}  (compound {example})",fontsize=11,weight="bold",color=color)
        fig.text(.56,y+.135,f"JAK1  {row.jak1_ic50_nM:g} nM",fontsize=11)
        bound=">" if row.jak2_relation==">" else ""
        ratio=row.jak2_ic50_nM/row.jak1_ic50_nM
        fig.text(.77,y+.135,f"JAK2  {bound}{row.jak2_ic50_nM:,.0f} nM",fontsize=10)
        fig.text(.56,y+.078,f"JAK1 window  {bound}{ratio:.1f}×",fontsize=11,color=color)
        fig.text(.56,y+.022,verdict,fontsize=10,weight="bold",color=color)
        fig.add_artist(FancyArrowPatch((.395,.49),(.525,y+.12),arrowstyle="-|>",mutation_scale=17,lw=1.8,color=color,connectionstyle="arc3,rad=0",transform=fig.transFigure))
    fig.add_artist(plt.Line2D([.04,.96],[.168,.168],lw=.8,color="#AABAC0",transform=fig.transFigure))
    fig.text(.04,.115,f'{stats["hits"]:,} / {stats["eligible_pairs"]:,} eligible pairs  ({100*stats["hits"]/stats["eligible_pairs"]:.2f}%)',fontsize=12,weight="bold",color="#193849")
    fig.text(.04,.065,"Reached ≥10-fold JAK1 preference and retained JAK1 potency",fontsize=10,color="#193849")
    fig.text(.04,.018,f'Published measured analogues; equal-parent mean {stats["equal_parent_percent"]:.2f}%. Example source: US20160272632A1.',fontsize=8,color="#536571")
    for ext in ("png","pdf","svg"):
        fig.savefig(ROOT/"figures"/f"Graphical_Abstract.{ext}",dpi=600,bbox_inches="tight",pad_inches=.09)
    plt.close(fig)
    print("Graphical abstract rendered from original compound identities and assay values.")


if __name__=="__main__":
    main()
