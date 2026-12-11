"""Figure 1. Original assay values, accumulated target requirements and parent weighting."""
from io import BytesIO
import json
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image,ImageChops
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from jak_endpoints import ROOT,PROC,RES

def scaffold(data):
    constant="Nc1nn(C2(CC#N)CCN(C(=O)OC(C)(C)C)CC2)c2cc[nH]c(=O)c12"
    smiles=pd.read_parquet(PROC/"jak_wide.parquet").set_index("molecule_chembl_id").smiles
    for x in data.itertuples():
        assert Chem.CanonSmiles(x.alkyl_smiles+constant)==Chem.CanonSmiles(smiles.at[x.compound_id])
    mol=Chem.MolFromSmiles("*"+constant)
    draw=rdMolDraw2D.MolDraw2DCairo(1100,520)
    draw.drawOptions().atomLabels[0]="R"
    draw.drawOptions().useBWAtomPalette()
    draw.drawOptions().bondLineWidth=2.6
    rdMolDraw2D.PrepareAndDrawMolecule(draw,mol)
    draw.FinishDrawing()
    img=Image.open(BytesIO(draw.GetDrawingText())).convert("RGB")
    return img.crop(ImageChops.difference(img,Image.new("RGB",img.size,"white")).getbbox())

def heading(fig,x,y,t):
    fig.text(x,y,t,ha="left",va="top",size=11,weight="bold",color="#183648")
def panel(fig,rect,rows,xmax):
    ax=fig.add_axes(rect)
    for i,(label,rate,value) in enumerate(rows):
        y=len(rows)-1-i
        ax.text(0,y+.30,label,ha="left",size=9.4,color="#263945")
        ax.barh(y,rate,height=.23,color=["#447887","#326b77","#205866","#123d4e"][i])
        ax.text(rate+xmax*.022,y,value,va="center",size=8.6,color="#153948")
    ax.set_xlim(0,xmax)
    ax.set_ylim(-.33,len(rows)-.08)
    ax.axis("off")

def main():
    examples=pd.read_csv(ROOT/"data/raw/source_tables/US20160272632A1_examples.csv")
    j=json.loads((RES/"lead_source_audit.json").read_text())
    r=json.loads((RES/"preference_transition.json").read_text())
    a=j["lead_units"]["pooled"]
    colors=["#264858","#21746b","#964b30"]
    plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42})
    fig=plt.figure(figsize=(8.8,6.15),facecolor="white")
    heading(fig,.028,.97,"a   Two analogues of the same starting compound")
    m=fig.add_axes([.033,.607,.315,.274])
    m.imshow(scaffold(examples));m.axis("off")
    table=fig.add_axes([.37,.58,.602,.303]);table.axis("off")
    xpos=[0,.17,.55,.75,.99]
    for i,h in enumerate(["Example","R group","JAK1","JAK2","JAK2/JAK1"]):
        table.text(xpos[i],.95,h,ha="left" if i<2 else "right",weight="bold",fontsize=9,transform=table.transAxes)
    table.plot([0,1],[.82,.82],lw=.85,color="#aebbbd",transform=table.transAxes)
    for h,x in enumerate(examples.itertuples()):
        ratio=x.jak2_ic50_nM/x.jak1_ic50_nM
        rel=">" if x.jak2_relation==">" else ""
        values=[x.example,{"CC":"Ethyl","C":"Methyl","C1CCC1":"Cyclobutyl"}[x.alkyl_smiles],f"{x.jak1_ic50_nM:g}",rel+f"{x.jak2_ic50_nM:g}",rel+(f"{ratio:.2f}" if h==0 else f"{ratio:.1f}")+"×"]
        for i,val in enumerate(values):
            table.text(xpos[i],.64-.255*h,val,ha="left" if i<2 else "right",color=colors[h],fontsize=10,transform=table.transAxes)
    fig.text(.372,.563,"Original biochemical IC$_{50}$ values in nM (US20160272632A1).",fontsize=8.5,color="#455b64")
    fig.add_artist(plt.Line2D([.028,.97],[.523,.523],transform=fig.transFigure,lw=.7,color="#bac7c7"))
    heading(fig,.028,.494,"b   Criteria applied to the same pairs")
    heading(fig,.527,.494,"c   Weight assigned to each starting compound")
    z=r["target_profiles"]["JAK1"]
    rows=[]
    for label,count in [("≥10-fold preference for either kinase",r["n_transition"]),("≥10-fold preference for JAK1",z["preferred"]),("Also retains measured JAK1 potency",z["retained"]),("Also weakens JAK2 inhibition",z["retained_other_weaker"])]:
        rows.append((label,100*count/r["n_eligible"],f'{count:,}  ({100*count/r["n_eligible"]:.2f}%)'))
    panel(fig,[.030,.075,.465,.36],rows,20)
    rates=[("Each eligible pair once",100*a["hits"]/a["eligible_pairs"],f'{a["hits"]:,}/{a["eligible_pairs"]:,}'),
           ("Each eligible parent–neighbour direction",100*a["hits"]/a["directed"],f'{a["hits"]:,}/{a["directed"]:,}'),
           ("Each starting compound equally",a["equal_parent_percent"],f'mean of {a["parents"]:,} rates')]
    panel(fig,[.529,.123,.453,.312],[(name,val,f"{val:.2f}%  ({lab})") for name,val,lab in rates],15.2)
    fig.text(.03,.040,f'Among {r["n_eligible"]:,} pairs with a <3-fold member.',size=8,color="#455b64")
    fig.text(.53,.040,f'{a["positive_parents"]:,} starting compounds had a qualifying neighbour.',size=8,color="#455b64")
    for ext in ["png","pdf"]:
        fig.savefig(ROOT/"figures"/("fig1_lead_optimization."+ext),dpi=420,bbox_inches="tight",pad_inches=.13)
    plt.close(fig)

if __name__=="__main__":
    main()
