# Gene selection stability

This analysis consumes aggregate selected-gene lists produced by the native, matched-panel and directed cross-cohort experiments. It never uses patient-level expression or predictions and does not refit models.

Within cohort: frequency = number of outer-training folds selecting a gene / number of successful folds. Report all genes selected in at least one fold. Five complete folds yield ten pairwise Jaccard comparisons; empty/empty is undefined. Report mean pairwise Jaccard, counts selected in 5/5 and >=4/5 folds, and chance-corrected stability (1 minus the mean sample variance of gene inclusion divided by q(1-q), q = mean selected fraction; undefined when q=0 or 1). This accommodates varying native panel sizes, but comparisons at fixed k remain preferable. Partial runs retain descriptive frequencies and available pair rows but no five-fold summary stability. The uniform expected intersection k1*k2/p is a descriptive reference, not a hypothesis test.

Between LASSO and Elastic Net: compare fixed-k selections within the same cohort and outer fold; infeasible panels stay missing. Cross-source: compare full-source refit panels across six unordered cohort pairs per method and k. Count each source once, not once per target. Report the number of feasible sources/pairs and do not treat unequal denominators as directly comparable. Recurrent genes are exploratory, not clinically validated biomarkers; correlated expression can cause selection substitution, and shared gene IDs may differ in biology or measurement. No outer-test outcome is used to choose a final panel.

Run:
`python -m benchmark.gene_stability --native results/native --matched results/matched --cross results/cross_cohort --gene-universe datasets/common_genes.txt --output results/stability`
