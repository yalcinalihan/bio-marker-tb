"""Within-cohort matched-panel benchmark for limma gene scoring."""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmark.data_loader import COHORTS
from benchmark.scoring_runner import run_matched
from models.limma.limma import METHOD, get_panels


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohorts", nargs="+", choices=list(COHORTS), default=list(COHORTS))
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args()
    run_matched(METHOD, get_panels, a.cohorts, a.output)


if __name__ == "__main__":
    main()

