"""Participant-stratified nested CV: splits depend only on IDs and labels."""
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

def participant_folds(y, groups, n_splits=5, seed=42):
    """Yield positional sample indices; each participant stays in one fold."""
    y, groups = np.asarray(y), np.asarray(groups)
    if y.ndim != 1 or groups.ndim != 1 or len(y) != len(groups):
        raise ValueError("Expected aligned vectors")
    if pd.isna(groups).any() or set(np.unique(y)) != {0,1}:
        raise ValueError("Both binary labels and nonmissing groups required")
    meta = pd.DataFrame({"group": groups.astype(str), "label": y})
    if meta.groupby("group").label.nunique().max() != 1:
        raise ValueError("A participant has conflicting labels")
    patients = meta.drop_duplicates("group").sort_values("group").reset_index(drop=True)
    if patients.label.value_counts().min() < n_splits:
        raise ValueError("Insufficient participants in minority class")
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in cv.split(patients.group, patients.label):
        train = np.flatnonzero(meta.group.isin(patients.group.iloc[tr]).to_numpy())
        test = np.flatnonzero(meta.group.isin(patients.group.iloc[te]).to_numpy())
        yield train, test

def nested_folds(y, groups, outer_folds=5, inner_folds=3, seed=42):
    """Outer indices are global; inner indices are GLOBAL too, subsets of outer train."""
    y, groups = np.asarray(y), np.asarray(groups)
    for fold, (train, test) in enumerate(participant_folds(y, groups, outer_folds, seed)):
        inner = [(train[a], train[b]) for a,b in
                 participant_folds(y[train], groups[train], inner_folds, seed+fold+1)]
        yield {"fold": fold, "train": train, "test": test, "inner": inner}
