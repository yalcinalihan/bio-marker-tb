"""Validate actual matrices, nested folds and metric helpers; no model fitting."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .data_loader import load_cohort, COHORTS, ROOT
from .splits import nested_folds
from .metrics import binary_metrics, participant_metrics, jaccard

def check_split(y, groups, train, test, universe):
    assert not set(train) & set(test)
    assert set(train) | set(test) == set(universe)
    assert not set(groups[train]) & set(groups[test])
    assert set(y[train]) == {0,1} and set(y[test]) == {0,1}

def validate():
    cfg = json.loads((ROOT/"benchmark/config.json").read_text())
    report = {}
    for cohort in COHORTS:
        X,y,groups,meta = load_cohort(cohort)
        folds = list(nested_folds(y, groups, cfg["outer_folds"], cfg["inner_folds"], cfg["seed"]))
        seen = np.zeros(len(y), dtype=int)
        summary, assignments = [], []
        for f in folds:
            train,test = f["train"],f["test"]
            check_split(y,groups,train,test,np.arange(len(y)))
            seen[test] += 1
            inner_seen = np.zeros(len(y), dtype=int)
            for a,b in f["inner"]:
                check_split(y,groups,a,b,train)
                assert not set(groups[b]) & set(groups[test])
                inner_seen[b] += 1
            assert np.all(inner_seen[train] == 1) and np.all(inner_seen[test] == 0)
            assignments.append({"outer_test": sorted(set(groups[test])),
                                "inner_validation": [sorted(set(groups[b])) for a,b in f["inner"]]})
            summary.append({"fold": f["fold"], "test_samples": len(test),
                            "test_participants": len(set(groups[test])),
                            "test_positive_participants": len(set(groups[test][y[test]==1])),
                            "test_negative_participants": len(set(groups[test][y[test]==0]))})
        assert np.all(seen==1)
        digest = hashlib.sha256(json.dumps(assignments,sort_keys=True).encode()).hexdigest()
        report[cohort] = {"samples":len(y),"genes":X.shape[1],"participants":len(set(groups)),
                          "outer_folds":summary,"split_sha256":digest}
    assert binary_metrics([0,1],[0.1,0.9])["auroc"] == 1
    assert participant_metrics([0,0,1],[0.1,0.2,0.9],["a","a","b"])["n"] == 2
    assert jaccard(["a","b"],["b","c"]) == 1/3
    return report

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = validate()
    text = json.dumps(report, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text+"\n")
    print(text)
    print("All nested split and metric checks passed.")
