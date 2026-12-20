# Week 11 progress report — working draft

## 1. Methods
See [Methods draft](Methods_Draft.md) for cohort eligibility, preprocessing, data sources, four methods, evaluation protocols, metrics and the proposed statistical analysis. The exact limma runtime version and a clean-environment end-to-end reproduction must still be confirmed before finalizing the Methods section. The planned statistical tests have not yet been executed.

## 2. Execution status
Every cohort was evaluated using LASSO, elastic net, limma and random forest. Each cell below reports successful configurations out of 20 attempted per method/target cohort (4 within-cohort matched-panel configurations, 12 directed cross-cohort configurations with the cohort as test target, and 4 leave-one-cohort-out configurations). Native glmnet runs are additional to these matched-panel counts.

| Test cohort | LASSO | Elastic net | limma | Random forest |
|---|---:|---:|---:|---:|
| ACS | 15/20 (infeasible panels) | 20/20 complete | 20/20 complete | 20/20 complete |
| GC6-74 | 16/20 (infeasible panels) | 20/20 complete | 20/20 complete | 20/20 complete |
| Leicester | 16/20 (infeasible panels) | 20/20 complete | 20/20 complete | 20/20 complete |
| Brazil | 17/20 (infeasible panels) | 20/20 complete | 20/20 complete | 20/20 complete |

All 320 planned configurations were attempted, of which 304 produced complete metrics. Sixteen LASSO configurations were infeasible because a valid, sufficiently large panel could not be obtained under the prespecified selection procedure (5 within-cohort, 9 cross-cohort, 2 LOCO). No missing results were imputed. Three tools completed all matched-panel configurations on all four cohorts.

## 3. Preliminary results
Participant-level AUROC for leave-one-cohort-out (LOCO) evaluation using a fixed 20-gene panel. Each held-out target cohort was excluded from training.

| Target | LASSO | Elastic net | limma | Random forest |
|---|---:|---:|---:|---:|
| ACS | 0.796 | 0.833 | 0.806 | 0.706 |
| GC6-74 | 0.684 | 0.698 | 0.705 | 0.703 |
| Leicester | 0.915 | 0.934 | 0.965 | 0.951 |
| Brazil | 0.830 | 0.949 | 0.952 | 0.940 |
| Unweighted macro-average | 0.807 | 0.854 | 0.857 | 0.825 |

At this panel size, limma and elastic net have similar macro-average AUROCs. The GC6-74 cohort has comparatively lower AUROC for every method, suggesting a need to investigate differences in cohort composition, time-to-diagnosis and expression platform. The unexpected LASSO panel infeasibility is relevant to robustness; it is reported separately rather than treated as zero AUROC. These are preliminary descriptive comparisons, not statistically confirmed rankings. Other panel sizes and evaluation protocols may show different patterns.

## 4. Proposed revised timeline (confirm with both group members)
| Week | İrem | Alihan |
|---|---|---|
| 11 | Verify LASSO/elastic net results across ACS, GC6-74, Leicester and Brazil; document glmnet versions and settings; assemble execution and preliminary comparison tables. | Verify limma/random forest outputs across ACS, GC6-74, Leicester and Brazil; record exact runtime versions/settings; invite instructor alicakmak as collaborator. |
| 12 | Implement paired participant-level resampling and confidence intervals on common feasible panels in all four cohorts; investigate LASSO infeasible panels. | Export matched participant-level predictions in a controlled analysis environment for all four cohorts; extend stability analyses to limma/random forest; test clean environment install and end-to-end reproduction. |
| 13 | Finalize statistical comparison, Results and Discussion; verify tables and figures against actual runs. | Finalize scoring Methods, stability and reproducibility documentation; reproduce selected result from a clean checkout. Both: review complete manuscript and public repository before submission. |

## 5. Public repository
https://github.com/yalcinalihan/bio-marker-tb

The workflow runner, data preparation scripts, candidate Conda environment, and result tables are available in the repository. Clean Conda installation and full end-to-end reproduction have not yet been verified. Instructor collaborator invitation is pending confirmation by the repository owner.

## Result provenance
The glmnet matched, cross-cohort, LOCO and stability artifacts were generated in Colab from code commit `7cebd59e57e2d620e861bd251105330f13121fa5`, with R 4.6.2, glmnet 5.2, and scikit-learn 1.6.1. Transferred ZIP SHA-256: `4e738cf89f63832b1f9803eb27439a11cb49817d05c7495e79f70506f69cd053`. The archive passed ZIP integrity checks. Comparison tables were computed from these outputs and previously committed limma/random forest summaries with the shared comparison script. The public outputs contain aggregated metrics and gene IDs, not individual patient-level predictions.

## Additional preliminary stability analysis
The mean pairwise Jaccard similarity across five outer folds was calculated for all four methods, averaging only over cohorts with complete results for all four methods at each panel size. At k=10 (all four cohorts), LASSO = 0.161, elastic net = 0.261, limma = 0.369 and random forest = 0.153. The higher limma stability is descriptive; the result does not establish biological validity or statistically significant superiority. At k=20 and 50, only two and one cohorts respectively support a complete four-method comparison, so these macro averages should not be compared directly across panel sizes.
