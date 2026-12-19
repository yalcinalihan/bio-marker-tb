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

The observed Colab environment was Python 3.13.18, pandas 2.2.3, NumPy 2.4.6, and openpyxl 3.1.5. The Conda specification records these versions; solving that environment has not yet been tested.

```bash
conda env create -f environment.yml
conda activate tb-biomarker-benchmark
python datasets/download_data.py --output-dir data/raw
python datasets/preprocess.py --input-dir data/raw --output-dir data/processed_local
python datasets/export_public.py --input-dir data/processed_local --output-dir data/processed
```

Alternatively, see [the Colab runner](notebooks/01_Preprocessing.ipynb). Files downloaded from changing sources must match the input SHA-256 manifest or the downloader stops. Preserve the verified raw files for exact reproducibility.

- [Preprocessing audit](results/preprocessing_audit.json): aggregate results and checksums from the team's Colab run.
- [Common gene IDs](datasets/common_genes.txt): exact feature universe from that run.

The initial coursework focuses on four methods: LASSO, elastic net, limma and random forest importance. The [shared evaluation protocol](benchmark/README.md), participant-stratified nested validation splits and metric utilities are implemented. See [the split validation report](results/benchmark_validation.json) (infrastructure checks only). Native glmnet results and the matched-panel, directed-transfer, gene-stability, and [pooled leave-one-cohort-out](benchmark/LOCO.md) evaluation code are available. Pooled LOCO was run for both glmnet methods; integration of limma and random forest, uncertainty estimates and biological validation remain pending. The results are provisional and not clinical predictions.

## License

A permissive software license must be agreed by the project contributors before the final release. Original datasets retain their respective source terms; see [dataset provenance and use](datasets/datasets.md). No new license over the underlying datasets is asserted.
