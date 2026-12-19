"""Pooled leave-one-cohort-out validation with cohort-held-out inner tuning."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from benchmark.data_loader import COHORTS, load_cohort
from benchmark.metrics import participant_metrics
from benchmark.matched_classifier import C_GRID, predict_panel, fit_panel
from models.glmnet.run_matched import PANEL_SIZES, METHODS, get_panels
from models.glmnet.run_cross_cohort import evaluate_target


def training_pool(data, target):
    """Return training rows only, with study-scoped participant identifiers."""
    sources = [c for c in COHORTS if c != target]
    X = pd.concat([data[c][0] for c in sources], axis=0)
    y = np.concatenate([data[c][1] for c in sources])
    groups = np.concatenate([
        np.asarray([c + "::" + str(g) for g in data[c][2]]) for c in sources
    ])
    cohort = np.concatenate([np.repeat(c, len(data[c][1])) for c in sources])
    if not X.index.is_unique or not np.isfinite(X.to_numpy()).all():
        raise ValueError("Invalid pooled training matrix")
    inner = [(np.flatnonzero(cohort != c), np.flatnonzero(cohort == c)) for c in sources]
    for tr, va in inner:
        assert not set(groups[tr]) & set(groups[va])
        assert set(y[tr]) == {0, 1} and set(y[va]) == {0, 1}
    assert np.array_equal(np.sort(np.concatenate([va for _, va in inner])), np.arange(len(y)))
    return X, y, groups, sources, inner


def select_pooled(X, y, groups, sources, inner, lookup, method, k):
    """Optimize unweighted mean of inner held-out cohort participant AUROCs."""
    candidates = []
    for alpha in METHODS[method]:
        panels = [lookup.get((f"o0i{j}", alpha, k)) for j in range(len(inner))]
        if any(p is None for p in panels):
            continue
        for C in C_GRID:
            scores = {}
            for c, (tr, va), panel in zip(sources, inner, panels):
                ids = panel.gene_index.to_numpy(dtype=int)
                pred = predict_panel(X, y, groups, tr, va, ids, C)
                scores[c] = participant_metrics(y[va], pred, groups[va])["auroc"]
            candidates.append((float(np.mean(list(scores.values()))), alpha, C, scores))
    if not candidates:
        return {"status": "no_feasible_inner_cohort_candidate"}, None, None
    auc, alpha, C, scores = min(candidates, key=lambda r: (-round(r[0], 12), r[2], -r[1]))
    result = dict(alpha=alpha, C=C, inner_macro_auroc=auc, inner_cohort_auroc=scores)
    panel = lookup.get(("o0", alpha, k))
    if panel is None:
        return dict(result, status="pooled_refit_panel_infeasible"), None, None
    ids = panel.gene_index.to_numpy(dtype=int)
    fitted = fit_panel(X[:, ids], y, groups, C)
    result.update(status="ok", n_genes=k, lambda_ratio=float(panel.lambda_ratio.iloc[0]),
                  path_nonzero=int(panel.path_nonzero.iloc[0]))
    return result, panel, fitted


def check_data(data):
    """Only compare feature availability and sample identifiers across cohorts."""
    seen = set()
    reference = list(data[next(iter(COHORTS))][0].columns)
    for c in COHORTS:
        X, _, _, meta = data[c]
        ids = set(meta.sample_id)
        if seen & ids:
            raise ValueError(f"Duplicate sample IDs across cohorts: {c}")
        seen.update(ids)
        if list(X.columns) != reference:
            raise ValueError(f"Gene universe/order mismatch: {c}")


def run(data, targets, methods, output, panel_fitter=get_panels):
    check_data(data)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    records, summaries, genes = [], [], []
    for target in targets:
        X, y, groups, sources, inner = training_pool(data, target)
        # Only the three training cohorts are passed into the R fitter.
        lookup = panel_fitter(X, y, groups, [{"fold": 0, "train": np.arange(len(y)), "inner": inner}])
        print(f"Held-out target: {target}; training cohorts: {', '.join(sources)}", flush=True)
        for method in methods:
            for k in PANEL_SIZES:
                r, panel, fitted = select_pooled(X.to_numpy(), y, groups, sources, inner, lookup, method, k)
                _, ty, tg, _ = data[target]
                patients = pd.DataFrame({"label": ty, "group": tg}).drop_duplicates("group")
                result = dict(target=target, training_cohorts=sources, method=method, panel_size=k,
                              training_samples=len(y), training_participants=len(set(groups)),
                              target_participants=len(patients), target_progressors=int(patients.label.sum()), **r)
                if fitted is not None:
                    result.update(evaluate_target(fitted, panel, data[target]))
                    genes.extend(dict(target=target, method=method, panel_size=k, rank=int(g.rank), gene=g.gene)
                                 for g in panel.itertuples(index=False))
                records.append(result)
                m = result.get("participant", {})
                summary = {key: result.get(key) for key in ("target", "method", "panel_size", "status", "alpha", "C",
                           "inner_macro_auroc", "training_samples", "training_participants",
                           "target_participants", "target_progressors")}
                summary.update(training_cohorts=";".join(sources), auroc=m.get("auroc"),
                               ap=m.get("auprc_ap"), sensitivity=m.get("sensitivity"), specificity=m.get("specificity"))
                summaries.append(summary)
                print(json.dumps(summary, allow_nan=False), flush=True)
        (output / "glmnet_loco_metrics.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
        pd.DataFrame(summaries).to_csv(output / "glmnet_loco_summary.csv", index=False)
        pd.DataFrame(genes, columns=["target", "method", "panel_size", "rank", "gene"]).to_csv(
            output / "glmnet_loco_genes.csv", index=False)
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets", nargs="+", choices=list(COHORTS), default=list(COHORTS))
    ap.add_argument("--method", choices=list(METHODS))
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args()
    if len(a.targets) != len(set(a.targets)):
        ap.error("Duplicate targets")
    run({c: load_cohort(c) for c in COHORTS}, a.targets,
        [a.method] if a.method else list(METHODS), a.output)


if __name__ == "__main__":
    main()
