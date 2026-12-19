"""Load the committed samples-by-genes matrices without learned transforms."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data/processed"
COHORTS = {"acs": (232,107,66), "gc6_74": (412,334,98),
           "leicester": (203,102,14), "brazil": (37,37,16)}

def load_cohort(cohort, data_dir=DATA_DIR):
    """Return X (DataFrame), y, groups, and metadata in the same row order."""
    data_dir = Path(data_dir)
    if cohort not in COHORTS:
        raise ValueError(f"Unknown cohort: {cohort}")
    genes = (data_dir / "common_genes.txt").read_text().splitlines()
    if len(genes) != 12920 or len(set(genes)) != len(genes):
        raise ValueError("Unexpected shared gene universe")
    folder = data_dir / cohort
    meta = pd.read_csv(folder / "metadata.csv", dtype={"sample_id": str, "participant_id": str})
    X = pd.read_csv(folder / "expression.csv.gz", index_col=0)
    X.index = X.index.astype(str)
    if (not X.index.is_unique or not meta.sample_id.is_unique or
        meta[["sample_id","participant_id","label"]].isna().any().any() or
        set(X.index) != set(meta.sample_id) or
        not X.columns.is_unique or set(X.columns) != set(genes) or
        set(meta.label) != {0,1} or meta.groupby("participant_id").label.nunique().max() != 1):
        raise ValueError(f"Invalid metadata or matrix alignment: {cohort}")
    X = X.loc[meta.sample_id.tolist(), genes].astype(np.float64)
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError(f"Nonfinite expression: {cohort}")
    if (len(meta), meta.participant_id.nunique(), int(meta.label.sum())) != COHORTS[cohort]:
        raise ValueError(f"Unexpected cohort counts: {cohort}")
    return X, meta.label.to_numpy(dtype=int), meta.participant_id.to_numpy(), meta
