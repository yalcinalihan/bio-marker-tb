# LASSO (glmnet)
Implemented in the [shared native glmnet runner](../glmnet/README.md). The preliminary nested CV run on all four datasets completed successfully. See [summary](../../results/native/lasso_summary.csv) and [limitations](../../results/native/lasso_notes.md). This is native model evaluation; matched-panel downstream comparisons remain pending.

Run: `python models/lasso/lasso.py --output results/native` (alpha = 1).
