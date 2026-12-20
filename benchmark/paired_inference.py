"""Aggregate inference on verified, reconstructed held-out participant predictions.

No participant identifiers, labels or probabilities are written to disk.
The original fold gene panels and chosen ridge C are reused; neither selection
nor hyperparameter tuning is repeated. Refits must reproduce recorded metrics.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from benchmark.metrics import binary_metrics, participant_predictions
from benchmark.four_method_stability import METHODS, inputs
from benchmark.gene_stability import COHORTS, SIZES

def auc_rows(y, p):
    y=np.asarray(y); p=np.asarray(p)
    rank=rankdata(p,axis=-1)
    n1=y.sum(axis=-1); n0=y.shape[-1]-n1
    return ((rank*y).sum(axis=-1)-n1*(n1+1)/2)/(n1*n0)

def ap_rows(y, p):
    # Each tied-score positive receives precision measured at the end of its tie group.
    order=np.argsort(-p,axis=-1,kind="stable")
    scores=np.take_along_axis(p,order,axis=-1)
    truth=np.take_along_axis(y,order,axis=-1)
    n=truth.shape[-1]
    end=np.concatenate([scores[...,:-1]!=scores[...,1:], np.ones((*scores.shape[:-1],1),bool)],axis=-1)
    idx=np.broadcast_to(np.arange(n),truth.shape)
    last=np.minimum.accumulate(np.where(end,idx,n)[...,::-1],axis=-1)[...,::-1]
    precision=np.cumsum(truth,axis=-1)/np.arange(1,n+1)
    return (truth*np.take_along_axis(precision,last,axis=-1)).sum(axis=-1)/truth.sum(axis=-1)

def holm(p):
    p=np.asarray(p,float)
    order=np.argsort(p)
    q=np.empty_like(p)
    q[order]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[order]))
    return q

def inference(y, predictions, n_boot=2000, n_perm=10000, seed=42):
    y=np.asarray(y,int)
    if y.ndim!=1 or set(np.unique(y))!={0,1}: raise ValueError("Need two binary classes")
    for p in predictions.values():
        if np.shape(p)!=y.shape or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
            raise ValueError("Invalid aligned prediction")
    rng=np.random.default_rng(seed)
    idx=np.concatenate([rng.choice(np.flatnonzero(y==c),(n_boot,int((y==c).sum())),replace=True) for c in (0,1)],axis=1)
    boot_y=y[idx]
    samples={}; points={}; summaries=[]; pairs=[]
    for method,p in predictions.items():
        stats=binary_metrics(y,p)
        points[method]={"auroc":stats["auroc"],"ap":stats["auprc_ap"]}
        samples[method]={"auroc":auc_rows(boot_y,p[idx]),"ap":ap_rows(boot_y,p[idx])}
        for metric in ("auroc","ap"):
            lo,hi=np.quantile(samples[method][metric],[.025,.975])
            summaries.append(dict(method=method,metric=metric,estimate=points[method][metric],ci_low=lo,ci_high=hi))
    for a,b in itertools.combinations(predictions,2):
        obs=points[a]["auroc"]-points[b]["auroc"]
        hits=0
        for offset in range(0,n_perm,256):
            swap=rng.integers(0,2,(min(256,n_perm-offset),len(y)),dtype=np.int8).astype(bool)
            pa=np.where(swap,predictions[b],predictions[a]); pb=np.where(swap,predictions[a],predictions[b])
            diff=auc_rows(y,pa)-auc_rows(y,pb)
            hits+=int(np.sum(np.abs(diff)>=abs(obs)-1e-12))
        for metric in ("auroc","ap"):
            lo,hi=np.quantile(samples[a][metric]-samples[b][metric],[.025,.975])
            pairs.append(dict(method_a=a,method_b=b,metric=metric,difference=points[a][metric]-points[b][metric],
                              ci_low=lo,ci_high=hi,p_raw=(hits+1)/(n_perm+1) if metric=="auroc" else None))
    return summaries,pairs

def verify_metrics(y,p,expected,atol=1e-10):
    got=binary_metrics(y,p)
    for key in ("auroc","auprc_ap","sensitivity","specificity","n","positive"):
        if not np.isclose(got[key],expected[key],rtol=0,atol=atol):
            raise ValueError(f"Reconstructed {key} disagrees with recorded metric: {got[key]} vs {expected[key]}")

def reconstruct(X,y,groups,folds,record,panels):
    from benchmark.matched_classifier import predict_panel
    if not record["complete"]: return None
    pred=np.full(len(y),np.nan)
    fold_map={r["fold"]:r for r in record["folds"]}
    for f in folds:
        outer=f["fold"]; tr=f["train"]; te=f["test"]; r=fold_map[outer]
        panel=panels[panels.fold==outer].sort_values("rank")
        k=record["panel_size"]
        if r["status"]!="ok" or len(panel)!=k or panel.gene.nunique()!=k or list(panel["rank"])!=list(range(1,k+1)):
            raise ValueError("Invalid complete panel record")
        ids=X.columns.get_indexer(panel.gene)
        if (ids<0).any(): raise ValueError("Unknown panel gene")
        pred[te]=predict_panel(X.to_numpy(),y,groups,tr,te,ids,float(r["C"]))
        df=participant_predictions(y[te],pred[te],groups[te])
        verify_metrics(df.label,df.probability,r["participant"])
        verify_metrics(y[te],pred[te],r["sample"])
    df=participant_predictions(y,pred,groups)
    verify_metrics(df.label,df.probability,record["pooled_participant"])
    verify_metrics(y,pred,record["pooled_sample"])
    return df

def main():
    from benchmark.data_loader import load_cohort
    from benchmark.splits import nested_folds
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.exists() and any(a.output.iterdir()): raise ValueError("Output must be empty")
    cfg=json.loads((Path(__file__).parent/"config.json").read_text())
    records,table=inputs(a.results,"matched")
    expected=set(itertools.product(COHORTS,METHODS,SIZES))
    lookup={(r["cohort"],r["method"],r["panel_size"]):r for r in records}
    if set(lookup)!=expected or len(records)!=len(expected): raise ValueError("Incomplete or duplicate run grid")
    individual=[]; comparisons=[]; status=[]
    for cohort in COHORTS:
        X,y,groups,_=load_cohort(cohort)
        folds=list(nested_folds(y,groups,cfg["outer_folds"],cfg["inner_folds"],cfg["seed"]))
        for k in SIZES:
            pred={}
            ref=None
            for method in METHODS:
                record=lookup[cohort,method,k]
                panels=table[(table.cohort==cohort)&(table.method==method)&(table.panel_size==k)]
                df=reconstruct(X,y,groups,folds,record,panels)
                status.append(dict(cohort=cohort,panel_size=k,method=method,status="verified" if df is not None else "infeasible"))
                if df is None: continue
                if ref is None: ref=df[["group","label"]].copy()
                elif not ref.equals(df[["group","label"]]): raise ValueError("Mismatched participant ordering")
                pred[method]=df.probability.to_numpy()
            s,c=inference(ref.label.to_numpy(),pred)
            individual.extend(dict(cohort=cohort,panel_size=k,**r) for r in s)
            comparisons.extend(dict(cohort=cohort,panel_size=k,**r) for r in c)
            print(f"{cohort} k={k}: {len(pred)} method predictions verified",flush=True)
    comp=pd.DataFrame(comparisons)
    mask=comp.metric=="auroc"
    comp.loc[mask,"p_holm"]=holm(comp.loc[mask,"p_raw"].to_numpy())
    a.output.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(individual).to_csv(a.output/"participant_metric_ci.csv",index=False)
    comp.to_csv(a.output/"paired_method_differences.csv",index=False)
    pd.DataFrame(status).to_csv(a.output/"prediction_reconstruction_status.csv",index=False)
    print(f"{mask.sum()} feasible pairwise AUROC tests; Holm adjusted.",flush=True)

if __name__=="__main__":
    main()
