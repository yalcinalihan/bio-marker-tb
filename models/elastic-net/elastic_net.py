"""Elastic Net gene selection (glmnet, tuned alpha).

Run with --output and optionally --cohorts. Uses the shared nested-CV
implementation and the official R glmnet fitter. The method is fixed.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from models.glmnet.run_native import main


if __name__ == "__main__":
    main(fixed_method="elastic_net")
