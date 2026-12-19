# Methods — working manuscript draft

**Status (19 December 2026):** The four-cohort preprocessing and the LASSO and elastic net evaluation procedures are implemented. The limma and random forest procedures are planned but have not yet been verified against their implementations. Directed single-source transfer and pooled leave-one-cohort-out validation are distinct experiments; only the former has been implemented to date. Bracket-free pending sections below describe planned work, not completed experiments.

## Study design

This retrospective computational benchmark of prospective cohort data evaluates transcriptomic gene discovery methods for distinguishing individuals who subsequently develop active tuberculosis (TB) from individuals who do not progress during the observed follow-up. Two embedded gene selection methods (least absolute shrinkage and selection operator [LASSO] and elastic net) and two gene scoring methods (limma and random forest variable importance) constitute the current four-method coursework scope. The broader initial proposal also included mRMR and Boruta; these are outside the present implementation scope. We distinguish native sparse-model performance from the primary comparison of fixed-size gene panels evaluated using a common downstream classifier, and distinguish within-cohort discrimination from cross-cohort transferability.

## Data sources and eligibility

Four publicly available prospective cohorts were obtained from the NCBI Gene Expression Omnibus (GEO). Eligible measurements were linked to participant identifiers and the recorded progression outcome. Where longitudinal measurements were available, multiple eligible visits per participant were retained; known diagnosis-time measurements and samples with unresolved identity or relevant outcome were excluded according to the cohort-specific audit. The outcome is binary at participant level (progressor versus non-progressor). It is not a harmonized prediction horizon.

| Cohort | GEO accession | Specimen | Eligible samples (progressor samples) | Participant identifiers (progressors) |
|---|---|---|---:|---:|
| ACS | [GSE79362](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE79362) | Whole blood | 232 (66) | 107 (33) |
| GC6-74 | [GSE94438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94438) | Whole blood | 412 (98) | 334 (75) |
| Leicester | [GSE107993](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107993), [GSE107994](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107994) | Whole blood | 203 (14) | 102 (9) |
| Brazil | [GSE112104](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112104) | PBMC | 37 (16) | 37 (16) |
| Total | | | 884 (194) | 580 (133) |

ACS used the NCBI GRCh38.p13 gene-count matrix rather than the original splice-junction features; supplementary participant/visit mapping was required. Ninety-one blind samples without verified participant/draw mapping and 32 progressor samples without verified prediagnosis status were excluded. In GC6-74, 16 duplicate expression-code observations and six unlabelled observations were excluded. Leicester exclusions comprised 53 active/unknown-status observations, 24 reported outliers, 24 duplicate visits and nine diagnosis-time observations; non-progressors include both controls and individuals with latent TB infection. The Brazil analysis retained 37 eligible samples after excluding 14 active/unknown-status observations; the one-sample-per-participant assumption requires confirmation against the source metadata. Detailed eligibility rules, provenance and audit are provided in [datasets/datasets.md](../datasets/datasets.md) and [results/preprocessing_audit.json](../results/preprocessing_audit.json).

## Preprocessing and feature harmonization

Gene identifiers were mapped unambiguously to NCBI Entrez Gene IDs using pinned annotation resources; ambiguous or unmapped identifiers were excluded. Counts were transformed to log2(CPM + 1) separately within each sample for ACS, GC6-74 and Leicester. For Brazil, source-provided normalized counts were transformed using log2(x + 1). No imputation or cohort-wide fitted scaling was used during the preprocessing stage. The intersection of available gene identifiers across the four cohorts defined a common universe of 12,920 features, with identical column ordering. This intersection uses feature availability from all cohorts, including external targets, and therefore represents a retrospective fixed-universe benchmark rather than a prospectively locked assay. All subsequent model-dependent feature selection, ranking, fitted standardization and hyperparameter optimization are confined to training partitions. The normalized matrices, minimal labels, input provenance and SHA-256 checksums are versioned or referenced in the repository.

## Within-cohort evaluation

A common nested validation design uses five participant-stratified outer folds and three participant-stratified inner folds within each outer training set. Participants, rather than visits, are the units of splitting: all visits from a participant are assigned to one partition and no individual contributes visits to both a training and its corresponding evaluation set. The outer seed is 42; inner seeds are derived from the outer fold. Identical predefined splits are used for the two implemented methods and are intended to be reused by the scoring methods. Inner validation selects hyperparameters using pooled out-of-fold participant-level AUROC. All selection and preprocessing steps requiring fitted parameters are repeated in each inner training partition. After selection, models are refitted using the full outer training set and evaluated once on held-out participants. To prevent participants with many visits from dominating model fitting, the implemented glmnet and downstream classifier weight each training visit inversely to that participant's number of training visits; no additional class weighting is applied.

## Gene selection methods

### LASSO and elastic net

Binary logistic regression with combined L1/L2 regularization was implemented with the R package glmnet, orchestrated by separate Python entry points for LASSO and elastic net. For a vector of gene coefficients beta, an unpenalized intercept and mixing parameter alpha, the objective is weighted binomial negative log-likelihood plus the penalty

    lambda * [(1 - alpha) * ||beta||_2^2 / 2 + alpha * ||beta||_1].

LASSO uses alpha = 1; elastic net evaluates alpha in {0.10, 0.25, 0.50, 0.75, 0.90}. For every training partition, the lambda path comprises 25 log-spaced ratios from 1 to 0.005 times that partition's own maximum lambda. glmnet performs internal training-only standardization. Genes with absolute coefficient greater than 10^-12 are treated as selected. The native-model experiment tunes alpha and the lambda ratio using pooled inner participant AUROC; ties (AUROC rounded to 12 decimal places) favor a larger lambda ratio and then larger alpha. Native sparse classifiers are separately reported because their performance also reflects their classification and regularization properties, not only the quality of their selected panels. Convergence status is checked. Small-class warnings in the Leicester cohort and the specified hyperparameter-grid boundaries require particular attention when interpreting results.

### Limma and random forest importance — pending implementation verification

Limma will provide differential-expression-based gene scores and random forest will provide model-derived gene importance. Their exact design matrix, treatment of repeated visits, test statistic, importance definition, forest settings and tuning procedures must be documented from the corresponding implementations before the Methods section is finalized. Both methods should compute rankings on the applicable training partition only and use the same splits, gene universe, fixed panel sizes and downstream classifier as the embedded selectors. No claim that either method has been run is made here.

## Common classifier and matched gene panels

The primary comparison controls the gene panel size and classifier. Prespecified sizes are k = 5, 10, 20 and 50. For each training partition and alpha, the strongest lambda on the specified path with at least k nonzero coefficients is selected. Genes are ordered by the absolute product of their raw coefficient and the training-weighted gene standard deviation, with gene identifier used to break ties. The first k are retained. If fewer than k genes can be obtained, the candidate is infeasible; zero-coefficient features are never added to reach the requested size.

All panels are evaluated with L2-regularized logistic regression (scikit-learn, LBFGS solver, maximum 5,000 iterations) and training-fitted weighted standardization. Inverse-visit weights are normalized to mean one for the downstream classifier. Regularization parameter C is evaluated on {0.01, 0.1, 1, 10, 100}. For each panel size, selector alpha (when applicable) and C are chosen jointly by inner pooled participant AUROC, with ties favoring smaller C and then larger alpha. The training-only panel construction and classifier fitting are repeated on the full outer training set. All prespecified sizes are reported rather than selecting k based on outer-test performance. A configuration without feasible tuning or refitting is explicitly marked missing; pooled within-cohort metrics are reported only for configurations with all five outer folds completed.

## Cross-cohort validation

Directed cross-cohort transfer is an additional experiment to date for the two glmnet selectors. For each source cohort, five participant-stratified source-only validation folds (seed 42) are used to tune the fixed-size gene panel and common ridge classifier. The selected pipeline is refitted once with the full source dataset and evaluated independently in each of the three remaining target cohorts. This yields 12 directed source-target cohort pairs. Source-fitted gene selection, feature scaling and classifier parameters remain fixed during target evaluation; genes are aligned by Entrez ID. No target-label optimization, distribution adjustment, batch correction or recalibration is performed. No best panel size or source is selected using target outcomes.

**Pending: pooled leave-one-cohort-out (LOCO).** To satisfy the original proposal, a separate experiment must train on three pooled cohorts and evaluate on the held-out fourth cohort, repeating for all four targets. Its internal training validation and handling of cohort effects must be specified and implemented. The existing directed transfers do not constitute this experiment and will be reported separately.

## Performance metrics and stability

For participant-level evaluation, predicted probabilities of all eligible held-out visits from each participant are averaged. AUROC is the primary discrimination measure. Average precision (the stepwise precision-recall summary, not trapezoidal PR area), sensitivity and specificity at a fixed probability threshold of 0.5 are secondary metrics. Pooled held-out participant metrics and fold-level mean and standard deviation are reported for completed within-cohort configurations; sample-level metrics are secondary. Cross-cohort analyses report target-specific participant-level metrics. The fixed probability threshold is not evidence of clinically appropriate calibration. Confidence intervals, particularly for the small progression groups, remain to be implemented.

Selection stability is assessed across outer training folds. Gene selection frequency is the fraction of successful folds selecting a given gene. Pairwise Jaccard similarity is the intersection size divided by the union size; empty/empty comparisons are undefined. Five completed folds yield ten pairwise comparisons. Chance-corrected stability follows Nogueira et al.: one minus the mean unbiased sample variance of binary gene inclusion indicators divided by q(1-q), where q is the average selected fraction of the feature universe. This measure is undefined when q equals zero or one. Partial runs retain descriptive frequencies but not a complete five-fold summary. Between methods, matched-size panels are compared within the same cohort and outer fold. Cross-source stability compares full-source refit panels across the six unordered source pairs, counting each source once rather than once per target. Infeasible panels and their denominators are reported explicitly. Expected overlap k1*k2/p under uniform selection is descriptive, not a significance test.

## Software and reproducibility

The observed glmnet run used Python 3.13.18, NumPy 2.4.6, pandas 2.2.3, scikit-learn 1.6.1, R 4.6.2 and glmnet 5.2. The repository contains separate method entry points, fixed data provenance, seeds, common gene identifiers, shared evaluation utilities and reproducibility instructions. Native sparse models, matched-size evaluation, directed transfer and stability analyses are documented separately in [glmnet README](../models/glmnet/README.md), [matched-panel protocol](../benchmark/MATCHED_PANEL.md), [cross-cohort protocol](../benchmark/CROSS_COHORT.md) and [stability protocol](../benchmark/GENE_STABILITY.md). Runtime measurements were collected for native glmnet fits; a comparable computational resource analysis of all four methods has not yet been performed.

## Limitations and remaining analyses

The datasets differ in recruitment, specimen composition, platform, normalization, availability of longitudinal measurements and definitions of non-progression. The prediagnosis time windows are not yet harmonized; averaged visit probabilities therefore must not be interpreted as prediction at a single prespecified time horizon. Cohort-specific participant identifiers are not sufficient evidence of no overlapping individuals across studies. Common feature availability is not equivalent to comparable biological measurement. Small or imbalanced cohorts can produce uncertain estimates and infeasible panels. The analysis is an exploratory benchmark, not clinical validation.

Before manuscript submission: integrate and verify limma and random forest; complete pooled LOCO; clarify and harmonize prediction horizons and controls where feasible; calculate participant-level uncertainty; compare pathways and overlaps with published TB signatures; and collect comparable wall-clock time, peak memory, installation/reliability and usability information for the four methods. Document deviations from the original proposal and retain missing configurations explicitly rather than imputing performance.

## Method references

- Tibshirani R. Regression shrinkage and selection via the lasso. JRSS B (1996). https://doi.org/10.1111/j.2517-6161.1996.tb02080.x
- Zou H, Hastie T. Regularization and variable selection via the elastic net. JRSS B (2005). https://doi.org/10.1111/j.1467-9868.2005.00503.x
- Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. J Stat Softw (2010). https://doi.org/10.18637/jss.v033.i01
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol (2004). https://doi.org/10.2202/1544-6115.1027
- Breiman L. Random forests. Machine Learning (2001). https://doi.org/10.1023/A:1010933404324
- Nogueira S, Sechidis K, Brown G. On the stability of feature selection algorithms. JMLR 18(174):1–54 (2018). https://jmlr.org/papers/v18/17-514.html
