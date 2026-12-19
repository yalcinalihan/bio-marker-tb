"""Run native glmnet using the shared nested folds. No patient-level exports."""
import argparse
import itertools
import json
import subprocess
import tempfile
from pathlib import Path
import time
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from benchmark.data_loader import load_cohort, COHORTS
from benchmark.splits import nested_folds
from benchmark.metrics import participant_metrics, binary_metrics, jaccard

def run_cohort(cohort, method):
    started=time.monotonic()
    X,y,groups,meta=load_cohort(cohort)
    cfg=json.loads((ROOT/"benchmark/config.json").read_text())
    design=pd.DataFrame({"label":y,"group":groups,"outer":-1})
    folds=list(nested_folds(y,groups,cfg["outer_folds"],cfg["inner_folds"],cfg["seed"]))
    for f in folds:
        k=f["fold"]
        design.loc[f["test"],"outer"]=k
        design[f"inner{k}"]=-1
        for j,(_,v) in enumerate(f["inner"]):
            design.loc[v,f"inner{k}"]=j
        assert (design.loc[f["train"],f"inner{k}"]>=0).all()
    assert (design.outer>=0).all()
    with tempfile.TemporaryDirectory() as tmp:
        td=Path(tmp)
        np.asarray(X,dtype="<f8",order="C").tofile(td/"x.bin")
        (td/"genes.txt").write_text("\n".join(X.columns)+"\n")
        design.to_csv(td/"design.csv",index=False)
        subprocess.run(["Rscript",str(Path(__file__).with_name("fit_native.R")),str(td),method],check=True)
        predictions=pd.read_csv(td/"predictions.csv").sort_values("row")
        selections=pd.read_csv(td/"selected.csv",dtype={"gene":str})
        tuning=pd.read_csv(td/"tuning.csv").set_index("fold")
    assert np.array_equal(predictions.row.to_numpy(),np.arange(len(y)))
    assert np.array_equal(predictions.fold.to_numpy(),design.outer.to_numpy())
    prob=predictions.probability.to_numpy()
    sets=[]; fold_results=[]; gene_rows=[]
    for f in folds:
        k=f["fold"]; te=f["test"]; t=tuning.loc[k]
        s=selections.loc[selections.fold==k]
        sets.append(set(s.gene))
        assert len(sets[-1])==int(t.n_genes)
        fold_results.append({"fold":k,"alpha":float(t.alpha),"lambda_ratio":float(t.lambda_ratio),
            "lambda":float(t["lambda"]),"inner_auroc":float(t.inner_auroc),"n_genes":int(t.n_genes),
            "participant":participant_metrics(y[te],prob[te],groups[te]),
            "sample":binary_metrics(y[te],prob[te])})
        gene_rows.extend(dict(cohort=cohort,method=method,fold=k,gene=row.gene,coefficient=float(row.coefficient))
                         for row in s.itertuples(index=False))
    js=[jaccard(a,b) for a,b in itertools.combinations(sets,2)]
    valid=[v for v in js if np.isfinite(v)]
    result={"cohort":cohort,"method":method,"pooled_participant":participant_metrics(y,prob,groups),
             "pooled_sample":binary_metrics(y,prob),"folds":fold_results,
             "mean_fold_auroc":float(np.mean([f["participant"]["auroc"] for f in fold_results])),
             "sd_fold_auroc":float(np.std([f["participant"]["auroc"] for f in fold_results],ddof=1)),
             "mean_pairwise_jaccard":float(np.mean(valid)) if valid else None,
             "defined_jaccard_pairs":len(valid),"runtime_seconds":round(time.monotonic()-started,2)}
    return result,gene_rows

def main(fixed_method=None):
    p=argparse.ArgumentParser()
    if fixed_method is None:
        p.add_argument("--method",choices=["lasso","elastic_net"],required=True)
    elif fixed_method in ("lasso", "elastic_net"):
        p.set_defaults(method=fixed_method)
    else:
        raise ValueError(f"Unsupported method: {fixed_method}")
    p.add_argument("--cohorts",nargs="+",choices=list(COHORTS),default=list(COHORTS))
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    all_results=[]; genes=[]
    for cohort in args.cohorts:
        result,rows=run_cohort(cohort,args.method)
        all_results.append(result); genes.extend(rows)
        path=args.output/f"{args.method}_native_metrics.json"
        path.write_text(json.dumps(all_results,indent=2,allow_nan=False)+"\n")
        pd.DataFrame(genes,columns=["cohort","method","fold","gene","coefficient"]).to_csv(args.output/f"{args.method}_selected_genes.csv",index=False)
        print(json.dumps({k:result[k] for k in ["cohort","method","pooled_participant","mean_fold_auroc","sd_fold_auroc","mean_pairwise_jaccard","defined_jaccard_pairs","runtime_seconds"]}),flush=True)

if __name__=="__main__":
    main()
