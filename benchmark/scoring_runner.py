"""Shared evaluation engine for gene-scoring methods (limma, random forest).

Supports within-cohort matched-panel nested CV, directed cross-cohort transfer,
and pooled leave-one-cohort-out (LOCO) validation using the exact same folds,
common ridge classifier, and output schema as models/glmnet/.
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd

from benchmark.data_loader import COHORTS, load_cohort
from benchmark.splits import nested_folds, participant_folds
from benchmark.metrics import participant_metrics, binary_metrics, jaccard
from benchmark.matched_classifier import C_GRID, predict_panel, fit_panel, apply_panel

ROOT = Path(__file__).resolve().parents[1]
PANEL_SIZES = (5, 10, 20, 50)


def check_data(data):
    """Verify no duplicate sample IDs and identical gene universe/order across cohorts."""
    seen = set()
    cohorts = list(data.keys())
    reference = list(data[cohorts[0]][0].columns)
    for c in cohorts:
        X, _, _, meta = data[c]
        ids = set(meta.sample_id)
        if seen & ids:
            raise ValueError(f"Duplicate sample IDs across cohorts: {c}")
        seen.update(ids)
        if list(X.columns) != reference:
            raise ValueError(f"Gene universe/order mismatch: {c}")


def evaluate_target(fitted, panel, target):
    """Evaluate a frozen source model on a held-out target cohort by gene ID."""
    X, y, groups, _ = target
    names = panel.gene.tolist()
    assert len(names) == len(set(names))
    pred = apply_panel(fitted, X.loc[:, names].to_numpy())
    return {
        "participant": participant_metrics(y, pred, groups),
        "sample": binary_metrics(y, pred),
        "sample_probability_mean": float(np.mean(pred)),
        "sample_probability_min": float(np.min(pred)),
        "sample_probability_max": float(np.max(pred)),
    }


def evaluate_matched_cohort(X_np, y, groups, folds, lookup, method, k):
    """Nested within-cohort CV for a single scoring method and panel size k."""
    pred = np.full(len(y), np.nan)
    fold_rows, gene_rows, sets = [], [], []
    for f in folds:
        outer = f["fold"]
        train = f["train"]
        test = f["test"]
        inner_panels = [lookup.get((f"o{outer}i{j}", k)) for j in range(len(f["inner"]))]
        if any(p is None for p in inner_panels):
            fold_rows.append({"fold": outer, "status": "no_feasible_inner_candidate"})
            continue
        candidates = []
        for C in C_GRID:
            iv = np.full(len(y), np.nan)
            for (tr, va), p in zip(f["inner"], inner_panels):
                iv[va] = predict_panel(X_np, y, groups, tr, va, p.gene_index.to_numpy(dtype=int), C)
            assert np.isfinite(iv[train]).all()
            auc = participant_metrics(y[train], iv[train], groups[train])["auroc"]
            candidates.append((auc, C))
        # Ties favor smaller C (stronger ridge shrinkage).
        auc, C = min(candidates, key=lambda t: (-round(t[0], 12), t[1]))
        p = lookup.get((f"o{outer}", k))
        if p is None:
            fold_rows.append({"fold": outer, "status": "outer_panel_infeasible", "C": C, "inner_auroc": auc})
            continue
        pred[test] = predict_panel(X_np, y, groups, train, test, p.gene_index.to_numpy(dtype=int), C)
        sets.append(set(p.gene))
        fold_rows.append({
            "fold": outer,
            "status": "ok",
            "C": C,
            "inner_auroc": auc,
            "n_genes": k,
            "participant": participant_metrics(y[test], pred[test], groups[test]),
            "sample": binary_metrics(y[test], pred[test]),
        })
        gene_rows.extend(
            {"fold": outer, "rank": int(row.rank), "gene": row.gene, "score": float(row.score)}
            for row in p.itertuples(index=False)
        )
    complete = np.isfinite(pred).all()
    results = {
        "method": method,
        "panel_size": k,
        "complete": bool(complete),
        "folds": fold_rows,
        "completed_folds": len(sets),
        "pooled_participant": None,
        "pooled_sample": None,
        "mean_fold_auroc": None,
        "sd_fold_auroc": None,
        "mean_pairwise_jaccard": None,
    }
    if complete:
        scores = [r["participant"]["auroc"] for r in fold_rows]
        results.update(
            pooled_participant=participant_metrics(y, pred, groups),
            pooled_sample=binary_metrics(y, pred),
            mean_fold_auroc=float(np.mean(scores)),
            sd_fold_auroc=float(np.std(scores, ddof=1)),
            mean_pairwise_jaccard=float(np.mean([jaccard(s, t) for s, t in itertools.combinations(sets, 2)])),
        )
    return results, gene_rows


def run_matched(method, panel_fitter, cohorts, output, data=None, panel_sizes=PANEL_SIZES):
    """Run within-cohort matched-panel evaluation for a scoring method."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT / "benchmark/config.json").read_text())
    records, genes, summary = [], [], []
    for cohort in cohorts:
        t0 = time.perf_counter()
        X, y, groups, _ = data[cohort] if data is not None else load_cohort(cohort)
        folds = list(nested_folds(y, groups, cfg["outer_folds"], cfg["inner_folds"], cfg["seed"]))
        lookup = panel_fitter(X, y, groups, folds, panel_sizes=panel_sizes)
        fit_seconds = round(time.perf_counter() - t0, 3)
        X_np = X.to_numpy()
        for k in panel_sizes:
            r, g = evaluate_matched_cohort(X_np, y, groups, folds, lookup, method, k)
            r["cohort"] = cohort
            r["ranking_runtime_s"] = fit_seconds
            records.append(r)
            genes.extend(dict(cohort=cohort, method=method, panel_size=k, **row) for row in g)
            m = r["pooled_participant"] or {}
            s = dict(
                cohort=cohort,
                method=method,
                panel_size=k,
                complete=r["complete"],
                completed_folds=r["completed_folds"],
                auroc=m.get("auroc"),
                ap=m.get("auprc_ap"),
                sensitivity=m.get("sensitivity"),
                specificity=m.get("specificity"),
                mean_fold_auroc=r["mean_fold_auroc"],
                sd_fold_auroc=r["sd_fold_auroc"],
                jaccard=r["mean_pairwise_jaccard"],
                ranking_runtime_s=fit_seconds,
            )
            summary.append(s)
            print(json.dumps(s, allow_nan=False), flush=True)
        (output / f"{method}_matched_metrics.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
        pd.DataFrame(genes, columns=["cohort", "method", "panel_size", "fold", "rank", "gene", "score"]).to_csv(
            output / f"{method}_matched_genes.csv", index=False
        )
        pd.DataFrame(summary).to_csv(output / f"{method}_matched_summary.csv", index=False)
    return records


def select_source(X_np, y, groups, inner, lookup, k):
    """Tune ridge C using source OOF only, then refit on all source participants."""
    panels = [lookup.get((f"o0i{j}", k)) for j in range(len(inner))]
    if any(p is None for p in panels):
        return {"status": "no_feasible_source_cv_candidate"}, None, None
    candidates = []
    for C in C_GRID:
        iv = np.full(len(y), np.nan)
        for (tr, va), p in zip(inner, panels):
            iv[va] = predict_panel(X_np, y, groups, tr, va, p.gene_index.to_numpy(dtype=int), C)
        assert np.isfinite(iv).all()
        auc = participant_metrics(y, iv, groups)["auroc"]
        candidates.append((auc, C))
    auc, C = min(candidates, key=lambda t: (-round(t[0], 12), t[1]))
    r = {"C": C, "source_cv_auroc": auc}
    panel = lookup.get(("o0", k))
    if panel is None:
        return dict(r, status="source_refit_panel_infeasible"), None, None
    ids = panel.gene_index.to_numpy(dtype=int)
    fitted = fit_panel(X_np[:, ids], y, groups, C)
    r.update(status="ok", n_genes=k)
    return r, panel, fitted


def run_cross_cohort(method, panel_fitter, sources, output, data=None, panel_sizes=PANEL_SIZES):
    """Run directed single-source cross-cohort validation for a scoring method."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT / "benchmark/config.json").read_text())
    if data is None:
        data = {c: load_cohort(c) for c in COHORTS}
    check_data(data)
    all_cohorts = list(data.keys())
    summaries, records, genes = [], [], []
    for source in sources:
        t0 = time.perf_counter()
        X, y, groups, _ = data[source]
        inner = list(participant_folds(y, groups, n_splits=cfg["outer_folds"], seed=cfg["seed"]))
        lookup = panel_fitter(X, y, groups, [{"fold": 0, "train": np.arange(len(y)), "inner": inner}], panel_sizes=panel_sizes)
        fit_seconds = round(time.perf_counter() - t0, 3)
        X_np = X.to_numpy()
        for k in panel_sizes:
            r, panel, fitted = select_source(X_np, y, groups, inner, lookup, k)
            if panel is not None:
                genes.extend(
                    dict(source=source, method=method, panel_size=k, rank=int(g.rank), gene=g.gene, score=float(g.score))
                    for g in panel.itertuples(index=False)
                )
            for target in all_cohorts:
                if source == target:
                    continue
                result = dict(source=source, target=target, method=method, panel_size=k, ranking_runtime_s=fit_seconds, **r)
                _, ty, tg, _ = data[target]
                patients = pd.DataFrame({"label": ty, "group": tg}).drop_duplicates("group")
                result.update(target_participants=len(patients), target_progressors=int(patients.label.sum()))
                if fitted is not None:
                    result.update(evaluate_target(fitted, panel, data[target]))
                records.append(result)
                m = result.get("participant", {})
                summary = {
                    key: result.get(key)
                    for key in [
                        "source", "target", "method", "panel_size", "status", "C",
                        "source_cv_auroc", "target_participants", "target_progressors",
                        "sample_probability_mean", "sample_probability_min", "sample_probability_max",
                        "ranking_runtime_s",
                    ]
                }
                summary.update(
                    auroc=m.get("auroc"),
                    ap=m.get("auprc_ap"),
                    sensitivity=m.get("sensitivity"),
                    specificity=m.get("specificity"),
                )
                summaries.append(summary)
                print(json.dumps(summary, allow_nan=False), flush=True)
        (output / f"{method}_cross_cohort_metrics.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
        pd.DataFrame(summaries).to_csv(output / f"{method}_cross_cohort_summary.csv", index=False)
        pd.DataFrame(genes, columns=["source", "method", "panel_size", "rank", "gene", "score"]).to_csv(
            output / f"{method}_cross_cohort_genes.csv", index=False
        )
    return records


def training_pool(data, target):
    """Return pooled training rows for all cohorts except target, with study-scoped participant IDs."""
    sources = [c for c in data.keys() if c != target]
    X = pd.concat([data[c][0] for c in sources], axis=0)
    y = np.concatenate([data[c][1] for c in sources])
    groups = np.concatenate([np.asarray([c + "::" + str(g) for g in data[c][2]]) for c in sources])
    cohort = np.concatenate([np.repeat(c, len(data[c][1])) for c in sources])
    if not X.index.is_unique or not np.isfinite(X.to_numpy()).all():
        raise ValueError("Invalid pooled training matrix")
    inner = [(np.flatnonzero(cohort != c), np.flatnonzero(cohort == c)) for c in sources]
    for tr, va in inner:
        assert not set(groups[tr]) & set(groups[va])
        assert set(y[tr]) == {0, 1} and set(y[va]) == {0, 1}
    assert np.array_equal(np.sort(np.concatenate([va for _, va in inner])), np.arange(len(y)))
    return X, y, groups, sources, inner


def select_pooled(X_np, y, groups, sources, inner, lookup, k):
    """Optimize unweighted mean of inner held-out cohort participant AUROCs."""
    panels = [lookup.get((f"o0i{j}", k)) for j in range(len(inner))]
    if any(p is None for p in panels):
        return {"status": "no_feasible_inner_cohort_candidate"}, None, None
    candidates = []
    for C in C_GRID:
        scores = {}
        for c, (tr, va), panel in zip(sources, inner, panels):
            ids = panel.gene_index.to_numpy(dtype=int)
            pred = predict_panel(X_np, y, groups, tr, va, ids, C)
            scores[c] = participant_metrics(y[va], pred, groups[va])["auroc"]
        candidates.append((float(np.mean(list(scores.values()))), C, scores))
    auc, C, scores = min(candidates, key=lambda r: (-round(r[0], 12), r[1]))
    result = dict(C=C, inner_macro_auroc=auc, inner_cohort_auroc=scores)
    panel = lookup.get(("o0", k))
    if panel is None:
        return dict(result, status="pooled_refit_panel_infeasible"), None, None
    ids = panel.gene_index.to_numpy(dtype=int)
    fitted = fit_panel(X_np[:, ids], y, groups, C)
    result.update(status="ok", n_genes=k)
    return result, panel, fitted


def run_loco(method, panel_fitter, targets, output, data=None, panel_sizes=PANEL_SIZES):
    """Run pooled leave-one-cohort-out validation for a scoring method."""
    if data is None:
        data = {c: load_cohort(c) for c in COHORTS}
    check_data(data)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    records, summaries, genes = [], [], []
    for target in targets:
        t0 = time.perf_counter()
        X, y, groups, sources, inner = training_pool(data, target)
        lookup = panel_fitter(X, y, groups, [{"fold": 0, "train": np.arange(len(y)), "inner": inner}], panel_sizes=panel_sizes)
        fit_seconds = round(time.perf_counter() - t0, 3)
        print(f"Held-out target: {target}; training cohorts: {', '.join(sources)}", flush=True)
        X_np = X.to_numpy()
        for k in panel_sizes:
            r, panel, fitted = select_pooled(X_np, y, groups, sources, inner, lookup, k)
            _, ty, tg, _ = data[target]
            patients = pd.DataFrame({"label": ty, "group": tg}).drop_duplicates("group")
            result = dict(
                target=target,
                training_cohorts=sources,
                method=method,
                panel_size=k,
                training_samples=len(y),
                training_participants=len(set(groups)),
                target_participants=len(patients),
                target_progressors=int(patients.label.sum()),
                ranking_runtime_s=fit_seconds,
                **r,
            )
            if fitted is not None:
                result.update(evaluate_target(fitted, panel, data[target]))
                genes.extend(
                    dict(target=target, method=method, panel_size=k, rank=int(g.rank), gene=g.gene, score=float(g.score))
                    for g in panel.itertuples(index=False)
                )
            records.append(result)
            m = result.get("participant", {})
            summary = {
                key: result.get(key)
                for key in (
                    "target", "method", "panel_size", "status", "C",
                    "inner_macro_auroc", "training_samples", "training_participants",
                    "target_participants", "target_progressors", "ranking_runtime_s",
                )
            }
            summary.update(
                training_cohorts=";".join(sources),
                auroc=m.get("auroc"),
                ap=m.get("auprc_ap"),
                sensitivity=m.get("sensitivity"),
                specificity=m.get("specificity"),
            )
            summaries.append(summary)
            print(json.dumps(summary, allow_nan=False), flush=True)
        (output / f"{method}_loco_metrics.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
        pd.DataFrame(summaries).to_csv(output / f"{method}_loco_summary.csv", index=False)
        pd.DataFrame(genes, columns=["target", "method", "panel_size", "rank", "gene", "score"]).to_csv(
            output / f"{method}_loco_genes.csv", index=False
        )
    return records

