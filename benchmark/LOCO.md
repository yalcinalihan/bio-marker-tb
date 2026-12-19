# Pooled leave-one-cohort-out validation

Each outer experiment holds out one of ACS, GC6-74, Leicester and Brazil. The other three cohorts form the training pool, with participant identifiers scoped by cohort. The internal validation also holds out entire cohorts: each of the three training cohorts serves once as validation while the other two are used for fitting. The held-out outer target enters neither panel selection nor tuning, standardization or fitting. Shared gene availability is still fixed retrospectively; no claim of independent biological individuals beyond study IDs.

The existing glmnet panel fitter and shared ridge classifier are reused with k = 5, 10, 20, 50. Tune alpha and C using the unweighted mean of the three held-out inner cohorts' participant AUROCs, rather than pooled AUROC across heterogeneous cohorts. Ties prefer smaller C, then larger alpha. Train-only standardization and inverse-visit participant weights are retained; no additional cohort weighting, batch adjustment or target recalibration. Refit on all three training cohorts once, then evaluate the frozen pipeline on the outer target. Report each target separately, including AP and sensitivity/specificity at 0.5; report infeasible configurations explicitly. This yields 4 targets x 2 methods x 4 panel sizes = 32 planned configurations, distinct from the existing 96 directed single-source configurations.

Run from repository root after restoring processed matrices and installing the existing Python and R glmnet dependencies:

```bash
python datasets/materialize_processed.py
python models/glmnet/run_loco.py --output results/loco
```

Optional: `--targets brazil` or `--method lasso`. Outputs are aggregate metrics and selected gene IDs only. A synthetic test checks target isolation, repeated participant identifiers, missing configurations and invariance of tuning to outer target-label changes; it mocks the R panel fitter, so it does not establish real-data performance.

```bash
python -m unittest discover -s tests -p test_loco.py
```

The protocol was implemented and the real-data glmnet evaluation completed in Colab. Aggregate outputs are retained separately from this source commit. Statistical uncertainty and calibration limitations must be assessed before drawing conclusions. Limma and random forest integration and confidence intervals remain pending.
