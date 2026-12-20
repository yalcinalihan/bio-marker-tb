"""Compare all four methods' held-out selection panels using committed aggregate artifacts."""
import argparse
import itertools
import json
from pathlib import Path
import pandas as pd
from benchmark.gene_stability import COHORTS, SIZES, fold_sets, analyze_folds, between_methods, cross_source

METHODS = ("lasso", "elastic_net", "limma", "random_forest")
PREFIXES = ("glmnet", "limma", "random_forest")

def inputs(results, experiment):
    records, tables = [], []
    for prefix in PREFIXES:
        folder = results / experiment
        records.extend(json.loads((folder / f"{prefix}_{experiment}_metrics.json").read_text()))
        tables.append(pd.read_csv(folder / f"{prefix}_{experiment}_genes.csv", dtype={"gene": str}))
    return records, pd.concat(tables, ignore_index=True)

def analyze(results, universe, output):
    records, table = inputs(results, "matched")
    panels = fold_sets(records, table, "matched", universe)
    expected = set(itertools.product(COHORTS, METHODS, SIZES))
    if set(panels) != expected:
        raise ValueError("Unexpected or incomplete matched panel grid")
    for key, sets in panels.items():
        if any(len(genes) != key[2] for genes in sets.values()):
            raise ValueError(f"Wrong panel size: {key}")
    summaries, frequencies, pairs = analyze_folds(panels, "matched", len(universe))
    between = between_methods(panels, len(universe), METHODS)
    records, table = inputs(results, "cross_cohort")
    expected_cross = {(s,t,m,k) for s,t in itertools.permutations(COHORTS,2) for m in METHODS for k in SIZES}
    actual_cross = [(r["source"],r["target"],r["method"],r["panel_size"]) for r in records]
    if len(actual_cross)!=len(expected_cross) or set(actual_cross)!=expected_cross:
        raise ValueError("Unexpected or incomplete cross-cohort grid")
    cross, cross_freq, cross_pairs = cross_source(table, records, universe, METHODS)
    summary = pd.DataFrame(summaries)
    # Fair cohort macro summaries on the same complete configurations for every method.
    complete = summary.pivot(index=["panel_size","cohort"], columns="method", values="mean_jaccard").dropna()
    macro = complete.groupby(level="panel_size").mean().reindex(SIZES)
    macro["shared_cohorts"] = complete.groupby(level="panel_size").size().reindex(SIZES, fill_value=0)
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in {
        "matched_stability_summary.csv": summaries,
        "matched_gene_frequency.csv": frequencies,
        "within_method_fold_overlap.csv": pairs,
        "between_method_fold_overlap.csv": between,
        "cross_source_stability_summary.csv": cross,
        "cross_source_gene_frequency.csv": cross_freq,
        "cross_source_overlap.csv": cross_pairs,
    }.items():
        pd.DataFrame(rows).to_csv(output / name, index=False)
    macro.to_csv(output / "matched_complete_case_macro_jaccard.csv")
    print(macro.to_string())

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--gene-universe",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    universe=set(a.gene_universe.read_text().splitlines())
    if len(universe)!=12920: raise ValueError("Incorrect common gene universe")
    analyze(a.results,universe,a.output)
