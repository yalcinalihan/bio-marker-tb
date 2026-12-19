# Shared evaluation protocol (initial coursework)
Four methods: LASSO and elastic net (R glmnet, Python orchestration); limma and random forest importance (gene scoring/ranking). This is infrastructure, not model performance results.

## Run
From repository root:
```bash
python datasets/materialize_processed.py
python -m benchmark.validate
```
Tested environment should be recorded with each result. Requires Python, NumPy, pandas and scikit-learn; use scikit-learn 1.6.1 for identical folds.

## Within-cohort nested CV
Five outer folds and three inner folds, seed 42. Stratify on one record per participant, then expand to all visits. Both classes must exist in every partition. Outer test participants must never participate in ranking, selection, scaling, tuning or fitting. Inner indices returned by nested_folds are global indices into that cohort's original data; do not index an outer-training subset with them without remapping. Refit all learned steps on outer training only after tuning; predict outer test once. Use identical folds for every method. Outer test labels may only be used for evaluation.

## Endpoints and comparison
Predict progression using binary labels. Report participant-level AUROC and average precision (AP / stepwise PR area) as primary and secondary discrimination measures respectively, plus sensitivity and specificity at the prespecified probability threshold 0.5. Mean predicted probabilities over a participant's eligible held-out visits; report sample-level metrics separately, acknowledging repeated measures. Report each outer fold, and pooled out-of-fold participant metrics with fold-to-fold variability. This is a retrospective evaluation over eligible visits, not a validated single-visit clinical prediction. For a clinical prediction-horizon evaluation, additional prediagnosis time-window harmonization is required.

Gene ranking (limma, RF importance) and gene selection (glmnet nonzero coefficients) are not identical outputs. For fair downstream prediction comparisons, agree on a shared training-only classifier and panel-size policy before fitting models; report realized gene counts and native glmnet predictions separately if used. For stability report pairwise Jaccard across outer-training selected gene sets; empty/empty is undefined. Do not choose panels or thresholds using outer-test labels. No cross-cohort claim until separate external validation is run.

The initial settings are in config.json. Cross-cohort evaluation, class weighting, panel sizes and hyperparameter grids are follow-up experimental decisions, not implemented in this infrastructure.
