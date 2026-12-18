"""Export benchmark matrices and only the four metadata fields needed for evaluation."""
import argparse
import csv
import shutil
from pathlib import Path

COHORTS = ("acs", "gc6_74", "leicester", "brazil")
FIELDS = ("sample_id", "participant_id", "label", "cohort")

def export(source, destination):
    if source.resolve() == destination.resolve():
        raise ValueError("Source and destination must differ; preserve full local metadata.")
    destination.mkdir(parents=True, exist_ok=True)
    for cohort in COHORTS:
        src, dst = source / cohort, destination / cohort
        dst.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src / "expression.csv.gz", dst / "expression.csv.gz")
        with (src / "metadata.csv").open(newline="", encoding="utf-8") as f, \
             (dst / "metadata.csv").open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, fieldnames=FIELDS)
            writer.writeheader()
            for row in csv.DictReader(f):
                writer.writerow({**{k: row[k] for k in FIELDS[:3]}, "cohort": cohort})
    for filename in ("common_genes.txt", "preprocessing_audit.json"):
        shutil.copyfile(source / filename, destination / filename)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    export(args.input_dir, args.output_dir)
