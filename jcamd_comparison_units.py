"""Summarise the published JAK1 comparisons in the two Table S7 files.

With Python 3.9+ run `python jcamd_comparison_units.py` from the supplementary
archive root or supply its path as the first argument. The script uses the
Python standard library and writes three CSV summaries to results/.
All operations on observed log potencies use exact decimals.
"""
from collections import defaultdict
from decimal import Decimal as D
import csv
from pathlib import Path
import sys

def write_csv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def calculate(root):
    results=root/"results"
    summaries=[]
    for scope,filename in [("pooled","TableS7_preference_transition.csv"),
            ("first_document","TableS7_within_source_IC50.csv")]:
        with (results/filename).open(encoding="utf-8-sig",newline="") as f:
            data=[r for r in csv.DictReader(f) if r["favored_isoform"]=="JAK1"]
        groups=defaultdict(dict)
        gains=[]
        for r in data:
            key=(r.get("document_chembl_id",""),r["selective_id"])
            value=D(r["selective_JAK1_pChEMBL"])-D(r["weak_JAK1_pChEMBL"])
            if r["weak_id"] in groups[key]:
                raise ValueError("Duplicate directed comparison")
            groups[key][r["weak_id"]]=value
            gains.append(value)
        out=[]
        for (document,partner),pairs in sorted(groups.items()):
            vals=pairs.values()
            out.append(dict(document_id=document,partner_id=partner,
                distinct_starts=len(pairs),retained=sum(g>=0 for g in vals),
                lower=sum(g<0 for g in vals),min_gain=min(vals),max_gain=max(vals),
                both_outcomes=int(min(vals)<0<=max(vals)),
                gains_and_losses_ge_030=int(min(vals)<=D("-0.30") and max(vals)>=D("0.30"))))
        write_csv(results/f"TableS7_repeated_{scope}.csv",out)
        summaries.append(dict(scope=scope,comparisons=len(gains),
            unique_start_ids=len({r["weak_id"] for r in data}),unique_partner_ids=len({r["selective_id"] for r in data}),
            improved=sum(g>0 for g in gains),equal=sum(g==0 for g in gains),
            lower=sum(g<0 for g in gains),lower_ge_030=sum(g<=D("-0.30") for g in gains),
            lower_ge_050=sum(g<=D("-0.50") for g in gains),groups=len(out),
            groups_with_multiple_starts=sum(r["distinct_starts"]>1 for r in out),
            groups_with_both_outcomes=sum(r["both_outcomes"] for r in out),
            groups_with_both_ge_030=sum(r["gains_and_losses_ge_030"] for r in out)))
    write_csv(results/"TableS7_comparison_units.csv",summaries)
    return summaries

if __name__=="__main__":
    for row in calculate(Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()):
        print(row)
