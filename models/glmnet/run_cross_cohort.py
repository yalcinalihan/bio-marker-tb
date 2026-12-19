"""Source-only tuned, directed cross-cohort validation of matched gene panels."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from benchmark.data_loader import COHORTS, load_cohort
from benchmark.splits import participant_folds
from benchmark.metrics import participant_metrics, binary_metrics
from benchmark.matched_classifier import C_GRID, predict_panel, fit_panel, apply_panel
from models.glmnet.run_matched import PANEL_SIZES, METHODS, get_panels

def select_source(X,y,groups,inner,lookup,method,k):
    """Tune using source OOF only, then refit on all source participants."""
    candidates=[]
    for alpha in METHODS[method]:
        panels=[lookup.get(("o0i"+str(j),alpha,k)) for j in range(len(inner))]
        if any(p is None for p in panels):
            continue
        for C in C_GRID:
            iv=np.full(len(y),np.nan)
            for (tr,va),p in zip(inner,panels):
                iv[va]=predict_panel(X,y,groups,tr,va,p.gene_index.to_numpy(dtype=int),C)
            assert np.isfinite(iv).all()
            auc=participant_metrics(y,iv,groups)["auroc"]
            candidates.append((auc,alpha,C))
    if not candidates:
        return {"status":"no_feasible_source_cv_candidate"},None,None
    auc,alpha,C=min(candidates,key=lambda t:(-round(t[0],12),t[2],-t[1]))
    r={"alpha":alpha,"C":C,"source_cv_auroc":auc}
    panel=lookup.get(("o0",alpha,k))
    if panel is None:
        return dict(r,status="source_refit_panel_infeasible"),None,None
    ids=panel.gene_index.to_numpy(dtype=int)
    fitted=fit_panel(X[:,ids],y,groups,C)
    r.update(status="ok",lambda_ratio=float(panel.lambda_ratio.iloc[0]),
             path_nonzero=int(panel.path_nonzero.iloc[0]),n_genes=k)
    return r,panel,fitted

def evaluate_target(fitted,panel,target):
    X,y,groups,meta=target
    # Match by gene identifier, not by assumed column position.
    names=panel.gene.tolist()
    assert len(names)==len(set(names))
    pred=apply_panel(fitted,X.loc[:,names].to_numpy())
    return {"participant":participant_metrics(y,pred,groups),"sample":binary_metrics(y,pred),
            "sample_probability_mean":float(np.mean(pred)),
            "sample_probability_min":float(np.min(pred)),
            "sample_probability_max":float(np.max(pred))}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources",nargs="+",choices=list(COHORTS),default=list(COHORTS))
    ap.add_argument("--method",choices=list(METHODS))
    ap.add_argument("--output",type=Path,required=True)
    a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((ROOT/"benchmark/config.json").read_text())
    # Read each source/target; target outcomes never enter fit or selection.
    data={c:load_cohort(c) for c in COHORTS}
    # Exact sample IDs must not recur in two cohorts; participant codes are
    # study-specific, so no claim that this check establishes human independence.
    for i,c in enumerate(COHORTS):
        for d in list(COHORTS)[i+1:]:
            if set(data[c][3].sample_id)&set(data[d][3].sample_id):
                raise ValueError(f"Duplicate sample IDs across {c} and {d}")
            if set(data[c][0].columns)!=set(data[d][0].columns):
                raise ValueError(f"Gene universe mismatch: {c}, {d}")
    summaries=[]; records=[]; genes=[]
    for source in a.sources:
        X,y,groups,_=data[source]
        inner=list(participant_folds(y,groups,n_splits=cfg["outer_folds"],seed=cfg["seed"]))
        # Reuse training-partition fitter: o0 is full source; o0i0..4 are
        # individual source tuning folds. No target rows in any R call.
        lookup=get_panels(X,y,groups,[{"fold":0,"train":np.arange(len(y)),"inner":inner}])
        for method in ([a.method] if a.method else METHODS):
            for k in PANEL_SIZES:
                r,panel,fitted=select_source(X.to_numpy(),y,groups,inner,lookup,method,k)
                if panel is not None:
                    genes.extend(dict(source=source,method=method,panel_size=k,rank=int(g.rank),gene=g.gene)
                                 for g in panel.itertuples(index=False))
                for target in COHORTS:
                    if source==target: continue
                    result=dict(source=source,target=target,method=method,panel_size=k,**r)
                    _,ty,tg,_=data[target]
                    patients=pd.DataFrame({"label":ty,"group":tg}).drop_duplicates("group")
                    result.update(target_participants=len(patients),target_progressors=int(patients.label.sum()))
                    if fitted is not None:
                        result.update(evaluate_target(fitted,panel,data[target]))
                    records.append(result)
                    m=result.get("participant",{})
                    summary={key:result.get(key) for key in ["source","target","method","panel_size","status","alpha","C",
                            "source_cv_auroc","target_participants","target_progressors","sample_probability_mean",
                            "sample_probability_min","sample_probability_max"]}
                    summary.update(auroc=m.get("auroc"),ap=m.get("auprc_ap"),
                                   sensitivity=m.get("sensitivity"),specificity=m.get("specificity"))
                    summaries.append(summary)
                    print(json.dumps(summary,allow_nan=False),flush=True)
        (a.output/"glmnet_cross_cohort_metrics.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")
        pd.DataFrame(summaries).to_csv(a.output/"glmnet_cross_cohort_summary.csv",index=False)
        pd.DataFrame(genes,columns=["source","method","panel_size","rank","gene"]).to_csv(a.output/"glmnet_cross_cohort_genes.csv",index=False)
if __name__=="__main__":
    main()
