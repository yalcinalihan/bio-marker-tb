"""Nested matched-panel benchmarking of LASSO and Elastic Net glmnet selectors."""
import argparse
import itertools
import json
import subprocess
import tempfile
from pathlib import Path
import sys
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from benchmark.data_loader import COHORTS, load_cohort
from benchmark.splits import nested_folds
from benchmark.metrics import participant_metrics, binary_metrics, jaccard
from benchmark.matched_classifier import predict_panel, C_GRID

PANEL_SIZES = (5,10,20,50)
METHODS = {"lasso": (1.0,), "elastic_net": (0.1,0.25,0.5,0.75,0.9)}

def get_panels(X, y, groups, folds):
    parts = []
    for f in folds:
        k=f["fold"]
        for name, indices in [(f"o{k}",f["train"])]+[(f"o{k}i{j}",tr) for j,(tr,va) in enumerate(f["inner"])]:
            parts.extend({"part":name,"row":int(i)} for i in indices)
    with tempfile.TemporaryDirectory() as td:
        td=Path(td)
        np.asarray(X,dtype="<f8",order="C").tofile(td/"x.bin")
        (td/"genes.txt").write_text("\n".join(X.columns)+"\n")
        pd.DataFrame({"label":y,"group":groups}).to_csv(td/"meta.csv",index=False)
        pd.DataFrame(parts).to_csv(td/"parts.csv",index=False)
        subprocess.run(["Rscript",str(Path(__file__).with_name("fit_panels.R")),str(td),",".join(map(str,PANEL_SIZES))],check=True)
        panels=pd.read_csv(td/"panels.csv",dtype={"gene":str,"part":str})
    lookup={}
    for (part,alpha,k),g in panels.groupby(["part","alpha","k"]):
        g=g.sort_values("rank")
        assert len(g)==k and g.gene_index.nunique()==k
        assert np.array_equal(X.columns.to_numpy()[g.gene_index.to_numpy(dtype=int)],g.gene.to_numpy())
        lookup[(part,float(alpha),int(k))]=g
    return lookup

def evaluate(X,y,groups,folds,lookup,method,k):
    pred=np.full(len(y),np.nan)
    fold_rows=[]; gene_rows=[]; sets=[]
    for f in folds:
        outer=f["fold"]; train=f["train"]; test=f["test"]
        candidates=[]
        for alpha in METHODS[method]:
            inner_panels=[lookup.get((f"o{outer}i{j}",alpha,k)) for j in range(len(f["inner"]))]
            if any(p is None for p in inner_panels):
                continue
            for C in C_GRID:
                iv=np.full(len(y),np.nan)
                for (tr,va),p in zip(f["inner"],inner_panels):
                    iv[va]=predict_panel(X,y,groups,tr,va,p.gene_index.to_numpy(dtype=int),C)
                assert np.isfinite(iv[train]).all()
                auc=participant_metrics(y[train],iv[train],groups[train])["auroc"]
                candidates.append((auc,alpha,C))
        if not candidates:
            fold_rows.append({"fold":outer,"status":"no_feasible_inner_candidate"})
            continue
        # Ties favor stronger ridge shrinkage, then more sparse selector.
        auc,alpha,C=min(candidates,key=lambda t:(-round(t[0],12),t[2],-t[1]))
        p=lookup.get((f"o{outer}",alpha,k))
        if p is None:
            fold_rows.append({"fold":outer,"status":"outer_panel_infeasible","alpha":alpha,"C":C,"inner_auroc":auc})
            continue
        pred[test]=predict_panel(X,y,groups,train,test,p.gene_index.to_numpy(dtype=int),C)
        sets.append(set(p.gene))
        fold_rows.append({"fold":outer,"status":"ok","alpha":alpha,"C":C,"inner_auroc":auc,
                          "lambda_ratio":float(p.lambda_ratio.iloc[0]),"path_nonzero":int(p.path_nonzero.iloc[0]),
                          "n_genes":k,"participant":participant_metrics(y[test],pred[test],groups[test]),
                          "sample":binary_metrics(y[test],pred[test])})
        gene_rows.extend({"fold":outer,"rank":int(row.rank),"gene":row.gene} for row in p.itertuples(index=False))
    complete=np.isfinite(pred).all()
    results={"method":method,"panel_size":k,"complete":bool(complete),"folds":fold_rows,
             "completed_folds":len(sets),"pooled_participant":None,"pooled_sample":None,
             "mean_fold_auroc":None,"sd_fold_auroc":None,"mean_pairwise_jaccard":None}
    if complete:
        scores=[r["participant"]["auroc"] for r in fold_rows]
        results.update(pooled_participant=participant_metrics(y,pred,groups),pooled_sample=binary_metrics(y,pred),
                       mean_fold_auroc=float(np.mean(scores)),sd_fold_auroc=float(np.std(scores,ddof=1)),
                       mean_pairwise_jaccard=float(np.mean([jaccard(s,t) for s,t in itertools.combinations(sets,2)])))
    return results,gene_rows

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cohorts",nargs="+",choices=list(COHORTS),default=list(COHORTS))
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((ROOT/"benchmark/config.json").read_text())
    records=[]; genes=[]; summary=[]
    for cohort in a.cohorts:
        X,y,groups,_=load_cohort(cohort)
        folds=list(nested_folds(y,groups,cfg["outer_folds"],cfg["inner_folds"],cfg["seed"]))
        lookup=get_panels(X,y,groups,folds)
        for method in METHODS:
            for k in PANEL_SIZES:
                r,g=evaluate(X.to_numpy(),y,groups,folds,lookup,method,k)
                r["cohort"]=cohort; records.append(r)
                genes.extend(dict(cohort=cohort,method=method,panel_size=k,**row) for row in g)
                m=r["pooled_participant"] or {}
                s=dict(cohort=cohort,method=method,panel_size=k,complete=r["complete"],completed_folds=r["completed_folds"],
                       auroc=m.get("auroc"),ap=m.get("auprc_ap"),sensitivity=m.get("sensitivity"),specificity=m.get("specificity"),
                       mean_fold_auroc=r["mean_fold_auroc"],sd_fold_auroc=r["sd_fold_auroc"],jaccard=r["mean_pairwise_jaccard"])
                summary.append(s); print(json.dumps(s,allow_nan=False),flush=True)
        (a.output/"glmnet_matched_metrics.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")
        pd.DataFrame(genes,columns=["cohort","method","panel_size","fold","rank","gene"]).to_csv(a.output/"glmnet_matched_genes.csv",index=False)
        pd.DataFrame(summary).to_csv(a.output/"glmnet_matched_summary.csv",index=False)
if __name__=="__main__":
    main()
