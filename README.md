# TB biomarker benchmark

Systematic comparison of transcriptomic biomarker discovery methods for prospective prediction of progression to active tuberculosis.

## Methods

The current coursework compares LASSO, elastic net, limma, and random forest importance. mRMR and Boruta were included in the broader original proposal but are outside the current four-method implementation scope. See the [working Methods manuscript](manuscript/Methods_Draft.md) for completed protocols, limitations, and pending analyses.

## Data and preprocessing

Four prospective cohorts: ACS (GSE79362), GC6-74 (GSE94438), Leicester (GSE107993 and GSE107994), and Brazil (GSE112104). See [datasets/datasets.md](datasets/datasets.md) for data sources, eligibility, gene harmonization, and limitations.

The preliminary Colab run generated 884 eligible samples (194 progressor and 690 non-progressor samples), from 580 participant identifiers, with 12,920 shared Entrez Gene IDs. Raw inputs and full clinical metadata remain outside Git. The benchmark export in `data/processed/` contains normalized expression matrices and minimal metadata (sample_id, participant_id, label, cohort).

## Use the committed processed benchmark

After cloning, run:

```bash
python datasets/materialize_processed.py
```

The three larger gzip matrices are stored as binary parts to accommodate the upload transport limit. The script restores the exact original gzip bytes and validates all four matrices against the SHA-256 manifest. Brazil is stored as a single gzip. Use `data/processed/<cohort>/expression.csv.gz` and `metadata.csv` for evaluation.

## Reproduce preprocessing

The observed Colab environment was Python 3.13.18, pandas 2.2.3, NumPy 2.4.6, and openpyxl 3.1.5. The tested Linux-64 Conda specification retains these versions. Two R packages are installed from verified source archives because the original all-Conda specification did not solve.

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate tb-biomarker-benchmark
bash scripts/install_r_packages.sh
python datasets/download_data.py --output-dir data/raw
python datasets/preprocess.py --input-dir data/raw --output-dir data/processed_local
python datasets/export_public.py --input-dir data/processed_local --output-dir data/processed
```

Alternatively, see [the Colab runner](notebooks/01_Preprocessing.ipynb). Files downloaded from changing sources must match the input SHA-256 manifest or the downloader stops. Preserve the verified raw files for exact reproducibility.

- [Preprocessing audit](results/preprocessing_audit.json): aggregate results and checksums from the team's Colab run.
- [Common gene IDs](datasets/common_genes.txt): exact feature universe from that run.

## Reproduce the full benchmark

From a fresh clone, create the Conda environment and install the pinned R source packages as above. The original all-Conda specification was unsatisfiable: `r-glmnet=5.2` was absent from the channel and available `bioconductor-limma` builds did not support R 4.6. The replacement uses Conda R 4.6.2 and source-installed glmnet 5.2, limma 4.0.1 and statmod 1.5.3. This is a verified clean Linux-64 installation; the scoring-method contributor has confirmed that the earlier limma scoring run used R 4.6.2 and limma 4.0.1. See [reproduction record](manuscript/Clean_Conda_Reproduction.md).

For an exact Linux-64 Conda package/build manifest and pinned pip dependency versions, alternatively use:

```bash
conda create --name tb-biomarker-benchmark --file conda-linux-64.lock.txt
conda activate tb-biomarker-benchmark
python -m pip install -r requirements-lock-linux-64.txt
bash scripts/install_r_packages.sh
```

The explicit lock is Linux-64 only; a different platform needs a separate build and validation. The R installer verifies SHA-256 for each source archive before compiling. Set thread limits to prevent nested BLAS thread oversubscription (random forest retains its configured parallel tree fitting).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
# Verify packages, matrix checksums, participant splits, and unit tests
python run_benchmark.py --output results_reproduction_check --validate-only

# Run all four methods; generates aggregate results in a new directory
python run_benchmark.py --output results_reproduction
```

To summarize existing aggregate result files without rerunning models:

```bash
python -m benchmark.compare_results --results results --output comparison_existing
```

The comparison includes a complete status grid, paired cohort/panel AUROC tables, and equal-cohort means only on complete configurations shared by all four methods. Native glmnet scores are excluded from that comparison.

The runner records the actual software versions and git commit in environment.json, and stops on a failed stage. It does not overwrite an existing nonempty result directory. It computes both native glmnet and four-method matched/cross-source stability, then reconstructs held-out predictions and verifies every recorded fold and pooled metric before aggregate inference. The inference code never writes individual predictions. Reproduce the four-method stability and inference independently:
```bash
python -m benchmark.four_method_stability --results results --gene-universe datasets/common_genes.txt --output stability_reproduction
python datasets/materialize_processed.py
python -m benchmark.paired_inference --results results --output inference_reproduction
```
For inference use the original scikit-learn version (1.6.1); the committed panels and tuned C values are reused, not reselected. The second command checks the input matrix hashes. Any reconstruction metric mismatch aborts inference.

## Evaluation and current status

The initial coursework focuses on four methods: LASSO, elastic net, limma, and random forest importance. The [shared evaluation protocol](benchmark/README.md), participant-stratified nested validation splits, metric utilities, shared ridge classifier (`benchmark/matched_classifier.py`), and gene-scoring runner (`benchmark/scoring_runner.py`) are implemented. See [the split validation report](results/benchmark_validation.json) (infrastructure checks only).

All four methods are implemented for within-cohort [matched-panel](benchmark/MATCHED_PANEL.md) (`k = 5, 10, 20, 50`), [directed cross-cohort transfer](benchmark/CROSS_COHORT.md), and [pooled leave-one-cohort-out](benchmark/LOCO.md) validation:

- **LASSO and elastic net** (R `glmnet`): see [models/glmnet/README.md](models/glmnet/README.md) (native results in `results/native/`).
- **limma** (weighted Bioconductor `limma`, `|t|` moderated t-statistic): see [models/limma/limma.md](models/limma/limma.md) or [the limma Colab runner](notebooks/02_Limma_Benchmark.ipynb).
- **Random forest importance** (weighted `scikit-learn` `RandomForestClassifier`, 1,000 trees, MDI): see [models/random-forest/random-forest.md](models/random-forest/random-forest.md) or [the Random Forest Colab runner](notebooks/03_RandomForest_Benchmark.ipynb).

Run synthetic unit tests after cloning:

```bash
python -m unittest discover -s tests -p "test_*.py" -v
```

Four-method stability tables have been calculated from committed gene lists. Paired inference has completed on all 59 feasible within-cohort configurations: 81 pairwise AUROC tests, nine nominal p-values below 0.05, and none below 0.05 after Holm correction. See results/inference/. Biological validation remains pending; the clean Conda installation and full benchmark reproduction passed (exit 0, 12 min 54 s). All 320 matched-panel experiment statuses and 304 valid performance results matched; two native LASSO AUROC values differed slightly (see reproduction record). Raw data downloading and preprocessing were not rerun in this test. The results are provisional and not clinical predictions.

## License

A permissive software license must be agreed by the project contributors before the final release. Original datasets retain their respective source terms; see [dataset provenance and use](datasets/datasets.md). No new license over the underlying datasets is asserted.
