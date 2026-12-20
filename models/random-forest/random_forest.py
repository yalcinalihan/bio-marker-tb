"""Training-only Random Forest gene importance scoring via scikit-learn."""
import hashlib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier

from benchmark.matched_classifier import participant_weights
from benchmark.scoring_runner import PANEL_SIZES

METHOD = "random_forest"
DEFAULT_N_ESTIMATORS = 1000
DEFAULT_SEED = 42


def _partition_seed(base_seed, part_name):
    digest = hashlib.sha256(f"{base_seed}:{part_name}".encode("utf-8")).digest()
    return int.from_bytes(digest[:4], "little") % (2**31 - 1)


def make_panel_fitter(n_estimators=DEFAULT_N_ESTIMATORS, seed=DEFAULT_SEED, n_jobs=-1):
    """Return a training-only panel fitter using weighted RandomForestClassifier MDI importance."""

    def get_panels(X, y, groups, folds, panel_sizes=PANEL_SIZES):
        X_np = X.to_numpy(dtype=np.float64)
        genes = X.columns.to_numpy()
        partitions = []
        seen = set()
        for f in folds:
            fold_id = f["fold"]
            for name, indices in [(f"o{fold_id}", f["train"])] + [
                (f"o{fold_id}i{j}", tr) for j, (tr, _) in enumerate(f["inner"])
            ]:
                if name not in seen:
                    seen.add(name)
                    partitions.append((name, np.asarray(indices, dtype=int)))

        lookup = {}
        for name, tr in partitions:
            yy = y[tr]
            assert set(yy) == {0, 1}, f"Both classes required in partition {name}"
            w = participant_weights(groups[tr])
            rf = RandomForestClassifier(
                n_estimators=n_estimators,
                max_features="sqrt",
                random_state=_partition_seed(seed, name),
                n_jobs=n_jobs,
            )
            rf.fit(X_np[tr], yy, sample_weight=w)
            imp = rf.feature_importances_
            valid = np.flatnonzero(np.isfinite(imp) & (imp > 0.0))
            if len(valid) == 0:
                continue
            # Sort descending by importance, breaking ties deterministically by gene ID.
            ordered = sorted(valid.tolist(), key=lambda idx: (-float(imp[idx]), str(genes[idx])))
            for k in panel_sizes:
                k = int(k)
                if len(ordered) < k:
                    continue
                ids = np.asarray(ordered[:k], dtype=int)
                lookup[(name, k)] = pd.DataFrame({
                    "part": name,
                    "k": k,
                    "rank": np.arange(1, k + 1, dtype=int),
                    "gene_index": ids,
                    "gene": genes[ids],
                    "score": imp[ids].astype(float),
                })
        return lookup

    return get_panels


get_panels = make_panel_fitter()

