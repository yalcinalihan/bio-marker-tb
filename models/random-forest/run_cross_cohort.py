"""Directed single-source cross-cohort validation for Random Forest gene importance."""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (str(ROOT), str(HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from benchmark.data_loader import COHORTS
from benchmark.scoring_runner import run_cross_cohort
from random_forest import METHOD, DEFAULT_N_ESTIMATORS, DEFAULT_SEED, make_panel_fitter


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sources", nargs="+", choices=list(COHORTS), default=list(COHORTS))
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--n-estimators", type=int, default=DEFAULT_N_ESTIMATORS)
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--n-jobs", type=int, default=-1)
    a = ap.parse_args()
    fitter = make_panel_fitter(n_estimators=a.n_estimators, seed=a.seed, n_jobs=a.n_jobs)
    run_cross_cohort(METHOD, fitter, a.sources, a.output)


if __name__ == "__main__":
    main()

