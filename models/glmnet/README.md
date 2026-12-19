# Preliminary native glmnet evaluation
This evaluates native sparse binomial logistic glmnet (LASSO or elastic net), not yet the common downstream-classifier gene-panel comparison. Python orchestrates the actual R glmnet implementation. All feature learning, standardization, alpha/lambda tuning and fitting are restricted to training folds. Inner selection maximizes pooled participant-level out-of-fold AUROC; each training visit is weighted by inverse number of visits for that participant, so participants receive equal total training weight. No class upweighting. Predictions are aggregated by mean within participant. Lambda uses 25 log-spaced fractions of each training fold's own maximum lambda (1 to 0.005); exact AUROC ties favor stronger regularization and then larger alpha. Alpha is 1 for LASSO and the grid 0.1, 0.25, 0.5, 0.75, 0.9 for elastic net. Fit convergence is checked. This is an initial, explicitly selected hyperparameter grid; boundary optima should be inspected.

Run after materializing matrices and installing benchmark requirements and R glmnet:
```bash
python models/lasso/lasso.py --output results/native
python models/elastic-net/elastic_net.py --output results/native
```
The two method-specific Python entry points lock the method and share the same runner and R fitter. The original `run_native.py --method ...` interface remains supported for notebook reproducibility.

The outputs contain aggregate metrics and training-fold gene coefficients, not patient-level predictions. Report pooled out-of-fold and per-fold participant-level metrics; sample metrics are secondary. A zero-gene model can occur; empty/empty Jaccard is undefined. No external validation or clinical prediction claims. A common downstream classifier and matched panel sizes are still needed for a fair comparison against limma and random forest rankings.
