"""Download and verify the exact preliminary benchmark inputs from public sources.

A changing upstream file is not an acceptable silent substitute. Keep the
verified originals, or explicitly revise the benchmark and its manifest.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path
from urllib.request import Request, urlopen

REPO = Path(__file__).resolve().parents[1]
MANIFEST = REPO / "results" / "preprocessing_audit.json"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
ACCESSIONS = ("GSE79362", "GSE94438", "GSE107993", "GSE107994", "GSE112104")


def geo_url(accession, folder, filename):
    return f"{GEO}/{accession[:-3]}nnn/{accession}/{folder}/{filename}"


def urls():
    sources = {f"{acc}_series_matrix.txt.gz":
               geo_url(acc, "matrix", f"{acc}_series_matrix.txt.gz")
               for acc in ACCESSIONS}
    files = {
        "GSE94438": "GSE94438_rawCounts_GeneNames_AllSamples.csv.gz",
        "GSE107993": "GSE107993_Raw_counts_Leicester_non_progressor_longitudnal_only.xlsx",
        "GSE107994": "GSE107994_Raw_counts_Leicester_with_progressor_longitudinal.xlsx",
        "GSE112104": "GSE112104_normalizedCounts_brazil_all51.csv.gz",
    }
    sources.update({name: geo_url(acc, "suppl", name) for acc, name in files.items()})
    name = "GSE79362_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    sources[name] = ("https://www.ncbi.nlm.nih.gov/geo/download/"
                     "?type=rnaseq_counts&acc=GSE79362&format=file&file=" + name)
    sources["1-s2.0-S0140673615013161-mmc2.xlsx"] = (
        "https://ars.els-cdn.com/content/image/1-s2.0-S0140673615013161-mmc2.xlsx")
    sources["Homo_sapiens.gene_info.gz"] = (
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz")
    return sources


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    expected = json.loads(MANIFEST.read_text())["input_sha256"]
    sources = urls()
    if set(sources) != set(expected):
        raise ValueError("Manifest and URL inventory differ")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    errors = []
    for name, url in sources.items():
        dest = args.output_dir / name
        if dest.exists():
            if digest(dest) == expected[name]:
                print("Verified existing:", name)
            else:
                errors.append(f"Existing file differs from manifest: {name}")
            continue
        if args.verify_only:
            errors.append(f"Missing: {name}")
            continue
        temp = dest.with_name(dest.name + ".part")
        try:
            print("Downloading:", name, flush=True)
            request = Request(url, headers={"User-Agent": "TB-benchmark/0.1 research reproduction"})
            with urlopen(request, timeout=120) as response, temp.open("wb") as f:
                shutil.copyfileobj(response, f)
            got = digest(temp)
            if got != expected[name]:
                raise ValueError(f"SHA-256 mismatch: expected {expected[name]}, got {got}")
            temp.replace(dest)
            print("Verified:", name)
        except Exception as exc:
            temp.unlink(missing_ok=True)
            errors.append(f"{name}: {exc}")
    if errors:
        raise SystemExit("Input verification failed:\n" + "\n".join(errors))
    print("All benchmark inputs verified.")


if __name__ == "__main__":
    main()
