"""Shared train-only ridge logistic classifier for matched gene panels."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from benchmark.metrics import participant_metrics

C_GRID = (0.01, 0.1, 1.0, 10.0, 100.0)

def participant_weights(groups):
    counts = pd.Series(groups).value_counts()
    w = 1.0 / pd.Series(groups).map(counts).to_numpy(dtype=float)
    return w / w.mean()

def predict_panel(X, y, groups, train, test, ids, C):
    """Fit on train, never fit scaling or classifier on test."""
    assert not set(groups[train]) & set(groups[test])
    assert len(ids) == len(set(ids)) > 0
    w = participant_weights(groups[train])
    scaler = StandardScaler().fit(X[np.ix_(train, ids)], sample_weight=w)
    model = LogisticRegression(C=C, solver="lbfgs", max_iter=5000)
    model.fit(scaler.transform(X[np.ix_(train, ids)]), y[train], sample_weight=w)
    if np.any(model.n_iter_ >= model.max_iter):
        raise RuntimeError("Ridge logistic convergence failure")
    return model.predict_proba(scaler.transform(X[np.ix_(test, ids)]))[:,1]
