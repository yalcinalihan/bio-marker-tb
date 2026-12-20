# Random Forest gene importance scoring

Ranks genes strictly within each training partition using `scikit-learn`'s `RandomForestClassifier` (`n_estimators = 1000`, `max_features = "sqrt"`, deterministic per-partition seed derived from `42`) with inverse-visit participant weights normalized to mean 1, matching `glmnet`, `limma`, and the shared downstream ridge classifier.

- **Score:** mean decrease in impurity (`feature_importances_`, strictly positive values only; no zero-importance padding), ties broken deterministically by Entrez gene ID.
- **Panel sizes:** `k = 5, 10, 20, 50` evaluated with the shared training-only ridge logistic classifier (`benchmark/matched_classifier.py`).
- **Requirements:** Python (`numpy`, `pandas`, `scikit-learn==1.6.1`).

## Run

After running `python datasets/materialize_processed.py`:

```bash
python models/random-forest/run_matched.py --output results/matched
python models/random-forest/run_cross_cohort.py --output results/cross_cohort
python models/random-forest/run_loco.py --output results/loco
```
