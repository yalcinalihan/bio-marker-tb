"""Combine four-method aggregate summaries, retaining infeasible and missing runs.

Input: result root containing matched/, cross_cohort/, and loco/.
Output: explicit per-configuration status, and AUROC comparisons on identical
complete configurations only. Native sparse models are deliberately excluded.
"""
import argparse
from pathlib import Path
import itertools
import pandas as pd

COHORTS = ("acs", "gc6_74", "leicester", "brazil")
METHODS = ("lasso", "elastic_net", "limma", "random_forest")
PANELS = (5, 10, 20, 50)
FILES = ("glmnet", "limma", "random_forest")
KEYS = {"matched": ["cohort"], "cross_cohort": ["source", "target"], "loco": ["target"]}
METRICS = ["auroc", "ap", "sensitivity", "specificity"]

def expected(experiment):
    if experiment == "cross_cohort":
        return [(s,t,k,m) for s,t in itertools.permutations(COHORTS,2)
                for k in PANELS for m in METHODS]
    return [(c,k,m) for c in COHORTS for k in PANELS for m in METHODS]

def combine(root, experiment):
    keys = KEYS[experiment] + ["panel_size", "method"]
    frames = []
    for prefix in FILES:
        path = root / experiment / f"{prefix}_{experiment}_summary.csv"
        if not path.exists():
            continue
        frame = pd.read_csv(path)
        if experiment == "matched":
            frame["status"] = frame["complete"].map(
                lambda v: "ok" if str(v).lower() == "true" else "incomplete_panel")
            if frame.loc[frame.status.eq("ok"),"completed_folds"].ne(5).any():
                raise ValueError(f"Complete matched configuration lacks five folds: {path}")
        require = keys + ["status"] + METRICS
        if frame[require].duplicated(subset=keys).any():
            raise ValueError(f"Duplicate configurations in {path}")
        frames.append(frame[require])
    base = pd.DataFrame(expected(experiment), columns=keys)
    if frames:
        data = pd.concat(frames, ignore_index=True)
        if data.duplicated(subset=keys).any():
            raise ValueError(f"Duplicate configurations in {experiment}")
        invalid = data.merge(base, how="left", on=keys, indicator=True)
        if invalid["_merge"].ne("both").any():
            raise ValueError(f"Unexpected configurations in {experiment}")
        base = base.merge(data, how="left", on=keys, validate="one_to_one")
    else:
        base["status"] = pd.NA
        for metric in METRICS:
            base[metric] = float("nan")
    base["status"] = base["status"].fillna("not_available")
    good = base.status.eq("ok")
    for metric in METRICS:
        if base.loc[good, metric].isna().any() or not base.loc[good, metric].between(0,1).all():
            raise ValueError(f"Invalid {metric} for completed {experiment} run")
    if base.loc[~good, METRICS].notna().any().any():
        raise ValueError(f"Unexpected metric for incomplete {experiment} run")
    comparison = base.pivot(index=KEYS[experiment]+["panel_size"],columns="method",values="auroc").reindex(columns=METHODS)
    complete = comparison.dropna()
    means = complete.groupby("panel_size").mean().reindex(PANELS)
    means["matched_configurations"] = complete.groupby("panel_size").size().reindex(PANELS,fill_value=0)
    return base, comparison, means

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.exists() and any(a.output.iterdir()):
        p.error("Output must be empty")
    a.output.mkdir(parents=True,exist_ok=True)
    statuses=[]
    for experiment in KEYS:
        rows,comparison,means=combine(a.results,experiment)
        rows.to_csv(a.output/f"{experiment}_four_method_metrics.csv",index=False)
        comparison.to_csv(a.output/f"{experiment}_auroc_comparison.csv")
        means.to_csv(a.output/f"{experiment}_complete_case_macro_auroc.csv")
        s=rows.groupby(["method","status"]).size().rename("configurations").reset_index()
        s.insert(0,"experiment",experiment)
        statuses.append(s)
    pd.concat(statuses,ignore_index=True).to_csv(a.output/"execution_status.csv",index=False)

if __name__=="__main__":
    main()
