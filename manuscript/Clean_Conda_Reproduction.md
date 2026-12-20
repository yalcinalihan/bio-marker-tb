# Clean environment reproduction (20 December 2026)

## Installation
A fresh clone of commit `b80ccc46e08f60c12b60bbdb273b977a468c1cbe` was used on Linux x86-64. Miniforge 26.9.4-2 was downloaded from its official release; installer SHA-256 `bbaf16b3897da24c4be50315934ba74848f617b4495982841d6a0a60e0edbbdf` matched the official GitHub release asset digest. The original `environment.yml` failed with LibMambaUnsatisfiableError: r-glmnet 5.2 was unavailable and available Bioconductor limma builds depended on older R versions. The revised specification solved using strict conda-forge channel priority, and all pip dependencies installed. `pip check` found no broken requirements.

To preserve the original glmnet and R versions, glmnet 5.2, limma 4.0.1 and statmod 1.5.3 were installed from official CRAN/Bioconductor source packages, with archive MD5 matching repository metadata and SHA-256 pinned in `scripts/install_r_packages.sh`. All three packages successfully built and loaded; the installer script expresses the same procedure (syntax checked). The Conda explicit package/build manifest and pip version lock are included for Linux-64. Installed versions: Python 3.13.18, R 4.6.2, glmnet 5.2, limma 4.0.1, statmod 1.5.3, numpy 2.4.6, pandas 2.2.3, scikit-learn 1.6.1, scipy 1.16.3, openpyxl 3.1.5. The prior scoring run's exact limma version remains unconfirmed; the clean run uses limma 4.0.1.

## Verification
- All four committed expression matrices reassembled and SHA-256 validated.
- All four cohort participant-stratified split SHA-256 values matched the previously committed validation report.
- All 10 automated unit tests passed in the newly installed Conda environment (7.686 s).
- Full model pipeline executed against the committed processed matrices with an unchanged clean worktree, writing to a new output directory. Exit code 0; wall time 12 min 54.324 s (21:08:54–21:21:48 local).

The benchmark runner starts from the committed, validated processed inputs. Downloading and regenerating all raw input data is a separate preprocessing reproduction step, not part of this model pipeline test.

Environment and aggregate validation output: `results/reproduction/`.

## Full-run comparison

| Experiment | Configurations | Matching status | Valid results | AUROC / AP / sensitivity / specificity matching (absolute tolerance 1e-10) |
|---|---:|---:|---:|---:|
| Within cohort matched | 64 | 64 | 59 | 59 |
| Directed cross cohort | 192 | 192 | 183 | 183 |
| Pooled LOCO | 64 | 64 | 62 | 62 |
| Total matched-panel experiments | 320 | 320 | 304 | 304 |

All 16 infeasible LASSO configurations matched status. All ten four-method comparison CSVs, eight four-method stability CSVs and three inference CSVs matched within absolute tolerance 1e-10. All 59 prediction reconstructions passed; 81 AUROC tests yielded nine nominal p-values below .05 and zero Holm-adjusted p-values below .05, identical to the prior inference outputs. Native glmnet is separate: six of eight AUROCs matched; native LASSO ACS changed from 0.720721 to 0.715807 and Leicester from 0.879331 to 0.884110 (maximum absolute difference 0.004914). Native AP also differed in these two cases. Sensitivity and specificity matched for all eight native runs. The source of this discrepancy is unconfirmed; numerical/library or fitting differences across platforms are plausible. No original results were overwritten.

Evidence: `results/reproduction/full_pipeline_verification.json`, `configuration_differences.csv`, `reproduction_summary.csv`, `output_manifest.json` and `execution_stages.txt`. Reproduction comparison script: `python -m benchmark.compare_reproduction --reference results --reproduced results_reproduction --output reproduction_comparison`.
