"""TB benchmark: provisional harmonization of four prospective cohorts.

Usage: python preprocess_v2.py --input-dir data/raw --output-dir data/processed
Add --metadata-only to validate eligibility without expression or annotation files.
ACS blind-test samples are explicitly excluded pending verified subject/draw mapping.
No feature selection, cross-sample scaling or imputation is performed here.
"""
import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ACCESSIONS = ["GSE79362", "GSE94438", "GSE107993", "GSE107994", "GSE112104"]
ANNOTATION = "Homo_sapiens.gene_info.gz"
SUPPLEMENT = "1-s2.0-S0140673615013161-mmc2.xlsx"
FILES = {
    "GSE79362": ("GSE79362_raw_counts_GRCh38.p13_NCBI.tsv.gz", "GeneID", [], "entrez"),
    "GSE94438": ("GSE94438_rawCounts_GeneNames_AllSamples.csv.gz", "Unnamed: 0", ["symbol"], "ensembl"),
    "GSE107993": ("GSE107993_Raw_counts_Leicester_non_progressor_longitudnal_only.xlsx", "Gene", ["Gene_name", "Gene_biotype"], "ensembl"),
    "GSE107994": ("GSE107994_Raw_counts_Leicester_with_progressor_longitudinal.xlsx", "Genes", ["Gene_name", "Gene_biotype"], "ensembl"),
    "GSE112104": ("GSE112104_normalizedCounts_brazil_all51.csv.gz", "Unnamed: 0", [], "symbol"),
}

def read_geo_metadata(path):
    fields = {}
    supplementary = []
    matrix_rows = None
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        for line in handle:
            row = next(csv.reader([line], delimiter="\t"))
            if not row:
                continue
            key, *values = row
            if key == "!Series_supplementary_file":
                supplementary.extend(values)
            elif key in {"!Sample_geo_accession", "!Sample_title"}:
                fields[key.removeprefix("!Sample_")] = values
            elif key == "!Sample_characteristics_ch1" and values:
                for i, value in enumerate(values):
                    name, sep, val = value.partition(": ")
                    if not sep or not name:
                        continue
                    name = {"previousdiagnosisoftb": "previous diagnosis of tb"}.get(name, name)
                    col = fields.setdefault(name, [None] * len(values))
                    if col[i] is not None and col[i] != val:
                        raise ValueError(f"Conflicting metadata for {name} in {path}")
                    col[i] = val
            elif key == "!series_matrix_table_begin":
                next(handle)
                matrix_rows = sum(1 for row in handle if row.strip() and not row.startswith("!series_matrix_table_end"))
                break
    return pd.DataFrame(fields), supplementary, matrix_rows



def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def make_metadata(root):
    frames = {g: read_geo_metadata(root / f"{g}_series_matrix.txt.gz")[0] for g in ACCESSIONS}
    for g, frame in frames.items():
        frame["accession"] = g

    # ACS training subset: join on verified participant, draw and matching bin.
    # Blind test titles are anonymized, so never join by row order.
    acs = frames["GSE79362"].copy()
    supplement = pd.read_excel(root / SUPPLEMENT, sheet_name="SupTab6_RNASeqMetadata", header=2)
    supplement = supplement[supplement["ACS cohort"].eq("Training")].copy()
    supplement["participant_id"] = supplement["Subject"].astype(str).str.replace("_", "", regex=False)
    supplement["draw"] = supplement["Draw"].astype(str)
    supplement["bin_key"] = pd.to_numeric(supplement["Demographic Bin"], errors="raise").astype("Int64")
    supplement["pp_days"] = pd.to_numeric(supplement["PP time to diagnosis"], errors="coerce")
    acs["participant_id"] = acs.title.str.extract(r"\((\d{2}_?\d{4})", expand=False).str.replace("_", "", regex=False)
    def parse_draw(title):
        day = re.search(r"PAXGENEDAY(\d+)", title, re.I)
        if day:
            return f"{int(day.group(1)):03d}D"
        if "PAXGENEIC" in title.upper():
            return "IC"
        if re.search(r"D0\d+uL", title, re.I):
            return "000D"
        return None
    acs["draw"] = acs.title.map(parse_draw)
    acs["bin_key"] = pd.to_numeric(acs["bin"], errors="coerce").astype("Int64")
    keys = ["participant_id", "draw", "bin_key"]
    require(not supplement.duplicated(keys).any(), "ACS supplement duplicate join key")
    acs = acs.merge(supplement[keys + ["pp_days", "ACS cohort"]], on=keys, how="left", validate="many_to_one")
    acs["sample_id"] = acs["geo_accession"]
    acs["source_column"] = acs["geo_accession"]
    acs["label"] = acs.group.map({"case (TB progressor)": 1, "control (non-progressor)": 0})
    acs["exclusion"] = ""
    acs.loc[acs["ACS cohort"].ne("Training"), "exclusion"] = "unverified_blind_test_mapping"
    acs.loc[acs.exclusion.eq("") & acs.label.eq(1) & ~acs.pp_days.gt(0), "exclusion"] = "not_verified_prediagnosis"
    acs.loc[acs.exclusion.eq("") & acs.label.isna(), "exclusion"] = "unknown_label"

    # GC6: repeated GEO records share one expression column; require agreement.
    gc = frames["GSE94438"].copy()
    gc["source_column"] = "X" + gc.code.astype(str)
    gc["sample_id"] = gc["source_column"]
    gc["participant_id"] = gc["site"].astype(str) + ":" + gc["subjectid"].astype(str)
    gc["label"] = gc.group.map({"case (TB)": 1, "Control": 0})
    check = ["subjectid", "site", "group", "time.from.exposure.months", "time.to.tb.months"]
    require(not gc.groupby("source_column")[check].nunique(dropna=False).gt(1).any().any(), "GC6 duplicate code metadata conflict")
    gc = gc.sort_values("geo_accession").reset_index(drop=True)
    gc["exclusion"] = ""
    gc.loc[gc.duplicated("source_column"), "exclusion"] = "duplicate_expression_code"
    gc.loc[gc.exclusion.eq("") & gc.label.isna(), "exclusion"] = "unknown_label"
    gc.loc[gc.exclusion.eq("") & gc.label.eq(1) & ~pd.to_numeric(gc["time.to.tb.months"], errors="coerce").gt(0), "exclusion"] = "not_verified_prediagnosis"

    # Leicester: keep prospective group labels, exclude flagged outliers and diagnosis visits.
    # Retain one record per patient/visit, preferring the first (non-progressor series).
    lei = pd.concat([frames["GSE107993"], frames["GSE107994"]], ignore_index=True)
    lei["source_column"] = lei.title
    lei["sample_id"] = lei.geo_accession
    lei["participant_id"] = lei.patient_id.astype(str)
    lei["label"] = lei.group.map({"Control": 0, "LTBI": 0, "LTBI_Progressor": 1})
    lei["exclusion"] = ""
    lei.loc[lei.label.isna(), "exclusion"] = "active_tb_or_unknown"
    lei.loc[lei.exclusion.eq("") & lei.outlier.ne("No"), "exclusion"] = "reported_outlier"
    at_diag = lei.timepoint_months.str.contains("Active_TB_diagnosed", case=False, na=False)
    lei.loc[lei.exclusion.eq("") & at_diag, "exclusion"] = "diagnosis_visit"
    eligible = lei.exclusion.eq("")
    visit_keys = ["patient_id", "visit_date"]
    require(not lei.loc[eligible].groupby(visit_keys)["label"].nunique().gt(1).any(), "Leicester patient/visit label conflict")
    duplicates = lei.loc[eligible].duplicated(visit_keys)
    lei.loc[duplicates.index[duplicates], "exclusion"] = "duplicate_patient_visit"

    br = frames["GSE112104"].copy()
    br["sample_id"] = br.title.str.split(":").str[0].str.strip()
    br["source_column"] = br.sample_id
    br["participant_id"] = br.sample_id
    br["group"] = br.sample_id.str.split("_").str[0]
    br["label"] = br.group.map({"P": 1, "NP": 0})
    br["exclusion"] = ""
    br.loc[br.label.isna(), "exclusion"] = "active_tb_or_unknown"
    br.loc[br.exclusion.eq("") & br.label.eq(1) & ~pd.to_numeric(br.days_to_tb, errors="coerce").gt(0), "exclusion"] = "not_verified_prediagnosis"

    result = {"acs": acs, "gc6_74": gc, "leicester": lei, "brazil": br}
    for name, frame in result.items():
        m = frame[frame.exclusion.eq("")]
        require(not m.sample_id.duplicated().any(), f"{name}: duplicate eligible sample")
        require(m.participant_id.notna().all() and m.participant_id.astype(str).str.len().gt(0).all(), f"{name}: missing participant")
        require(not m.groupby("participant_id").label.nunique().gt(1).any(), f"{name}: conflicting participant labels")
        require(set(m.label) == {0, 1}, f"{name}: both label classes needed")
    return result


def unique_mapping(rows, key, value):
    t = rows[[key, value]].dropna().drop_duplicates()
    t = t[(t[key] != "-") & (t[key] != "")]
    t = t[~t[key].duplicated(keep=False)]
    return t.set_index(key)[value]


def gene_maps(path):
    info = pd.read_csv(path, sep="\t", dtype=str, usecols=["GeneID", "Symbol", "dbXrefs"])
    require(not info.GeneID.duplicated().any(), "NCBI GeneID annotation duplicates")
    refs = info.assign(ensembl=info.dbXrefs.str.findall(r"(?:^|\|)Ensembl:(ENSG\d+)")).explode("ensembl")
    return {
        "entrez": pd.Series(info.GeneID.values, index=info.GeneID),
        "ensembl": unique_mapping(refs, "ensembl", "GeneID"),
        "symbol": unique_mapping(info, "Symbol", "GeneID"),
    }


def read_expression(root, accession, mapping, wanted):
    filename, id_col, drop, namespace = FILES[accession]
    path = root / filename
    if filename.endswith(".xlsx"):
        df = pd.read_excel(path, dtype={id_col: str})
    else:
        sep = "\t" if filename.endswith(".tsv.gz") else ","
        df = pd.read_csv(path, sep=sep, dtype={id_col: str})
    df = df.set_index(id_col).drop(columns=drop)
    require(not df.columns.duplicated().any(), f"{accession}: duplicate sample column")
    require(set(wanted).issubset(df.columns), f"{accession}: missing eligible expression columns")
    df = df.loc[:, wanted].apply(pd.to_numeric, errors="raise")
    arr = df.to_numpy(dtype=np.float64)
    require(np.isfinite(arr).all() and (arr >= 0).all(), f"{accession}: missing/negative/nonfinite expression")
    require((arr.sum(axis=0) > 0).all(), f"{accession}: zero library size")
    # Per-sample transforms only. Brazil values are already normalized by the source.
    if namespace == "symbol":
        values = np.log2(arr + 1)
        transform = "log2(source_normalized_counts + 1)"
    else:
        values = np.log2(arr / arr.sum(axis=0) * 1e6 + 1)
        transform = "log2(CPM + 1)"
    original = pd.Index(df.index.astype(str).str.strip())
    if namespace == "ensembl":
        original = original.str.replace(r"\.\d+$", "", regex=True)
    mapped = pd.Series(original).map(mapping[namespace])
    keep = mapped.notna() & ~mapped.duplicated(keep=False)
    # Remove every ambiguous duplicate instead of arbitrarily aggregating different genes.
    result = pd.DataFrame(values[keep.to_numpy()], index=mapped[keep].astype(str), columns=df.columns)
    result.index.name = "GeneID"
    return result, {"input_genes": len(df), "mapped_unique_genes": len(result),
                    "unmapped_genes": int(mapped.isna().sum()),
                    "ambiguous_duplicate_gene_rows": int((mapped.notna() & mapped.duplicated(keep=False)).sum()),
                    "transform": transform}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--metadata-only", action="store_true")
    args = parser.parse_args()
    root, out = args.input_dir, args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    frames = make_metadata(root)
    report = {}
    for name, frame in frames.items():
        dest = out / name
        dest.mkdir(exist_ok=True)
        frame.to_csv(dest / "sample_audit.csv", index=False)
        m = frame[frame.exclusion.eq("")].copy()
        m["label"] = m.label.astype(int)
        m.to_csv(dest / "metadata.csv", index=False)
        report[name] = {"input_metadata_rows": len(frame), "eligible_samples": len(m),
                        "progressor_samples": int(m.label.sum()), "non_progressor_samples": int((m.label == 0).sum()),
                        "participants": int(m.participant_id.nunique()),
                        "exclusions": frame.loc[frame.exclusion.ne(""), "exclusion"].value_counts().to_dict()}
        frames[name] = m
    if not args.metadata_only:
        mapping = gene_maps(root / ANNOTATION)
        matrices = {}
        for name, m in frames.items():
            parts = []
            qc = {}
            for accession, sub in m.groupby("accession", sort=False):
                matrix, details = read_expression(root, accession, mapping, sub.source_column.tolist())
                matrix.columns = sub.sample_id.tolist()
                parts.append(matrix)
                qc[accession] = details
            matrix = pd.concat(parts, axis=1, join="inner")
            matrix = matrix.loc[:, m.sample_id]
            require(not matrix.columns.duplicated().any(), f"{name}: duplicate final matrix columns")
            matrices[name] = matrix
            report[name]["expression_qc"] = qc
            report[name]["cohort_mapped_genes"] = len(matrix)
        common = sorted(set.intersection(*(set(m.index) for m in matrices.values())), key=int)
        require(len(common) > 0, "No common mapped genes")
        for name, matrix in matrices.items():
            dest = out / name
            matrix.loc[common].T.rename_axis("sample_id").to_csv(dest / "expression.csv.gz")
            report[name]["common_genes"] = len(common)
        (out / "common_genes.txt").write_text("\n".join(common) + "\n", encoding="utf-8")
        report["input_sha256"] = {p.name: sha256(p) for p in sorted(root.iterdir()) if p.is_file()}
        report["status"] = "provisional_harmonized_four_cohorts"
    else:
        report["status"] = "metadata_only"
    (out / "preprocessing_audit.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
