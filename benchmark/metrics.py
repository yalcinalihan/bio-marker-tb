"""Evaluate held-out predictions only; AP is the reported PR summary."""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix

def binary_metrics(y, probability, threshold=0.5):
    y, probability = np.asarray(y), np.asarray(probability, dtype=float)
    if y.ndim != 1 or probability.shape != y.shape or set(np.unique(y)) != {0,1}:
        raise ValueError("Expected aligned binary labels with both classes")
    if not np.isfinite(probability).all() or ((probability < 0) | (probability > 1)).any():
        raise ValueError("Expected finite probabilities in [0,1]")
    if not 0 <= threshold <= 1:
        raise ValueError("Probability threshold must be in [0,1]")
    tn, fp, fn, tp = confusion_matrix(y, probability >= threshold, labels=[0,1]).ravel()
    return {"auroc": float(roc_auc_score(y, probability)),
            "auprc_ap": float(average_precision_score(y, probability)),
            "sensitivity": float(tp/(tp+fn)), "specificity": float(tn/(tn+fp)),
            "threshold": float(threshold), "n": int(len(y)),
            "positive": int(np.sum(y == 1))}

def participant_predictions(y, probability, groups):
    """Mean probability across held-out visits for each participant."""
    df = pd.DataFrame({"group": groups, "label": y, "probability": probability})
    if df.isna().any().any() or df.groupby("group").label.nunique().max() != 1:
        raise ValueError("Missing or inconsistent participant predictions")
    return df.groupby("group", sort=True).agg(label=("label","first"),
               probability=("probability","mean")).reset_index()

def participant_metrics(y, probability, groups, threshold=0.5):
    df = participant_predictions(y, probability, groups)
    return binary_metrics(df.label, df.probability, threshold)

def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b)/len(a | b) if a or b else float("nan")
