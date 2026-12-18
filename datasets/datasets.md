# Datasets and preliminary preprocessing

| Cohort | GEO series | Eligible samples | Progressor samples | Non-progressor samples | Participant IDs | Shared genes |
|---|---|---:|---:|---:|---:|---:|
| ACS | [GSE79362](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE79362) | 232 | 66 | 166 | 107 | 12920 |
| GC6-74 | [GSE94438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94438) | 412 | 98 | 314 | 334 | 12920 |
| Leicester | [GSE107993](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107993), [GSE107994](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107994) | 203 | 14 | 189 | 102 | 12920 |
| Brazil | [GSE112104](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112104) | 37 | 16 | 21 | 37 | 12920 |

## Inputs and eligibility

Use the series metadata and corresponding expression matrices downloaded by `download_data.py`. ACS uses the NCBI-generated GRCh38.p13 gene-level count matrix, rather than the study's splice-junction counts. The Zak et al. supplementary table (DOI: 10.1016/S0140-6736(15)01316-1) supports ACS participant and sampling-time matching. The annotation file is human NCBI Gene Info.

- ACS: the 264 explicitly identifiable training samples were matched to the supplementary table by participant, draw and bin. The 91 blind-test samples could not be reliably matched to participant/draw and were left out; 32 further progressor samples lacked a positive per-protocol time to diagnosis.
- GC6-74: remove 16 duplicate expression-code records and 6 unlabelled samples. Repeated measurements share participant identifiers.
- Leicester: exclude active TB, reported outliers, diagnosis visits and duplicate participant/visit records using the documented deterministic series preference. Control and LTBI non-progressors are retained.
- Brazil: exclude active TB; retain 16 progressor and 21 non-progressor samples. One sample ID per participant is the provisional assumption.

Raw counts are transformed independently per sample with log2(CPM + 1). Brazil uses the source-provided normalized counts with log2(x + 1); normalization differences and PBMC versus whole-blood tissue are limitations for external generalization. Map gene IDs to NCBI Entrez IDs using exact unique mappings and discard ambiguous duplicate or unmapped rows. Intersect the four mapped feature universes by identifier availability only. No data-dependent feature selection, cross-sample scaling, or imputation takes place in this step.

Output per cohort: `expression.csv.gz` (samples × genes), `metadata.csv` (sample ID, participant ID, label and source fields), and `sample_audit.csv` (all records and exclusions). Label 1 = future progressor, label 0 = non-progressor. Group validation splits by participant; do not treat repeated samples as independent people. All learned transformations and feature selection must be fitted on training folds only.

The annotation version is pinned by its SHA-256 in the audit. Do not silently substitute updated annotation. Source URLs may change; verify all downloaded bytes against the manifest. The shared gene list and minimal benchmark export are available in the repository. Raw data, full local clinical metadata, and excluded-sample audits are not tracked.

## Public benchmark export and attribution

The exported expression values and sample order are unchanged from the preliminary preprocessing run. Only `sample_id`, `participant_id`, `label`, and `cohort` are retained in the public metadata. Participant identifiers are study codes, not names; they are required for participant-grouped evaluation. This is a minimized export, not a claim of complete anonymization. Keep original clinical metadata and sample audits separately.

GEO provides public molecular data for reuse and distribution, subject to any applicable rights of original submitters. See the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) and [NCBI data-use policies](https://www.ncbi.nlm.nih.gov/home/about/policies/). No additional license is applied to the source data. Cite the original studies and GEO accessions above when using the benchmark.

- ACS: Zak et al., *A blood RNA signature for tuberculosis disease risk: a prospective cohort study*, DOI [10.1016/S0140-6736(15)01316-1](https://doi.org/10.1016/S0140-6736(15)01316-1).
- GC6-74: [GSE94438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94438), original study [PMID 29624071](https://pubmed.ncbi.nlm.nih.gov/29624071/).
- Leicester: Singhania et al., *A modular transcriptional signature identifies phenotypic heterogeneity of human tuberculosis infection*, DOI [10.1038/s41467-018-04579-w](https://doi.org/10.1038/s41467-018-04579-w).
- Brazil: Leong et al., [GSE112104](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112104); original publication listed on the GEO/BioProject records.
