"""Quantify numerical and feasibility agreement between two benchmark runs."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

METRICS = ["auroc", "ap", "sensitivity", "specificity"]
GRID = {"matched": ["cohort","panel_size","method"],
        "cross_cohort": ["source","target","panel_size","method"],
        "loco": ["target","panel_size","method"]}

def native(folder):
    rows = []
    for method in ("lasso", "elastic_net"):
        for rec in json.loads((folder / "native" / f"{method}_native_metrics.json").read_text()):
            p=rec["pooled_participant"]
            rows.append(dict(cohort=rec["cohort"],method=method,status="ok",
                auroc=p["auroc"],ap=p["auprc_ap"],sensitivity=p["sensitivity"],specificity=p["specificity"]))
    return pd.DataFrame(rows)

def compare(a,b,keys,experiment):
    j=a.merge(b,on=keys,how="outer",validate="one_to_one",suffixes=("_reference","_reproduced"),indicator=True)
    j.insert(0,"experiment",experiment)
    j["status_match"]=(j["_merge"]=="both") & (j.status_reference==j.status_reproduced)
    both=(j.status_reference=="ok") & (j.status_reproduced=="ok")
    for m in METRICS:
        j[m+"_delta"]=(j[m+"_reproduced"]-j[m+"_reference"]).where(both)
    return j.drop(columns="_merge")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--reproduced",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.exists() and any(a.output.iterdir()): raise ValueError("Output must be empty")
    tables=[compare(native(a.reference),native(a.reproduced),["cohort","method"],"native")]
    for name,keys in GRID.items():
        f=Path("comparison")/f"{name}_four_method_metrics.csv"
        tables.append(compare(pd.read_csv(a.reference/f),pd.read_csv(a.reproduced/f),keys,name))
    all_rows=pd.concat(tables,ignore_index=True)
    summary=[]
    for (experiment,method),group in all_rows.groupby(["experiment","method"],sort=True):
        row=dict(experiment=experiment,method=method,configurations=len(group),
                 status_matches=int(group.status_match.sum()),paired_valid=int(group.auroc_delta.notna().sum()))
        for metric in METRICS:
            d=group[metric+"_delta"].dropna().abs()
            row[metric+"_exact_1e_10"]=int((d<=1e-10).sum())
            row[metric+"_max_abs_delta"]=d.max() if len(d) else np.nan
            row[metric+"_mean_abs_delta"]=d.mean() if len(d) else np.nan
        summary.append(row)
    a.output.mkdir(parents=True,exist_ok=True)
    all_rows.to_csv(a.output/"configuration_differences.csv",index=False)
    s=pd.DataFrame(summary)
    s.to_csv(a.output/"reproduction_summary.csv",index=False)
    print(s[["experiment","method","configurations","status_matches","paired_valid","auroc_exact_1e_10","auroc_max_abs_delta"]].to_string(index=False))

if __name__=="__main__": main()
