# limma gene scoring

Ranks genes strictly within each training partition using Bioconductor `limma` (`lmFit` + `eBayes`) with design `~ 1 + label` and inverse-visit participant weights (normalized to mean 1), matching the weighting policy of `glmnet` and the shared downstream ridge classifier.

- **Score:** absolute moderated t-statistic (`|t|`), ties broken deterministically by Entrez gene ID.
- **Panel sizes:** `k = 5, 10, 20, 50` evaluated with the shared training-only ridge logistic classifier (`benchmark/matched_classifier.py`).
- **Requirements:** Python (`numpy`, `pandas`, `scikit-learn`) and R with Bioconductor `limma`.

## Run

After running `python datasets/materialize_processed.py`:

```bash
python models/limma/run_matched.py --output results/matched
python models/limma/run_cross_cohort.py --output results/cross_cohort
python models/limma/run_loco.py --output results/loco
```
