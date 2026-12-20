"""Reproduce aggregate benchmark artifacts from the repository root.

The default run generates all four methods and all three matched-panel experiments,
as well as native glmnet results. It never publishes participant-level predictions.
An explicit new output directory prevents overwriting existing results.
"""
import argparse
import importlib.metadata as metadata
import json
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def run(*args):
    cmd = [str(x) for x in args]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error("--output must be a new or empty directory")
    out.mkdir(parents=True, exist_ok=True)
    py = sys.executable
    versions = {"python": platform.python_version(), "platform": platform.platform()}
    for package in ("numpy", "pandas", "scikit-learn", "scipy", "openpyxl"):
        versions[package] = metadata.version(package)
    versions["R_packages"] = subprocess.check_output(
        ["Rscript", "-e", 'cat(R.version.string, "\\n"); for (p in c("glmnet","limma")) cat(p, as.character(packageVersion(p)), "\\n")'],
        text=True, cwd=ROOT).strip()
    versions["git_commit"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip()
    versions["git_worktree_dirty"] = bool(subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"], text=True, cwd=ROOT).strip())
    (out / "environment.json").write_text(json.dumps(versions, indent=2) + "\n")
    run(py, "datasets/materialize_processed.py")
    run(py, "-m", "benchmark.validate", "--output", out / "benchmark_validation.json")
    run(py, "-m", "unittest", "discover", "-s", "tests", "-p", "test_*.py", "-v")
    if args.validate_only:
        return
    run(py, "models/lasso/lasso.py", "--output", out / "native")
    run(py, "models/elastic-net/elastic_net.py", "--output", out / "native")
    for experiment in ("matched", "cross_cohort", "loco"):
        for method in ("glmnet", "limma", "random-forest"):
            run(py, f"models/{method}/run_{experiment}.py", "--output", out / experiment)
    run(py, "-m", "benchmark.gene_stability", "--native", out / "native",
        "--matched", out / "matched", "--cross", out / "cross_cohort",
        "--gene-universe", ROOT / "datasets/common_genes.txt", "--output", out / "stability_glmnet")
    run(py, "-m", "benchmark.compare_results", "--results", out, "--output", out / "comparison")
    run(py, "-m", "benchmark.four_method_stability", "--results", out,
        "--gene-universe", ROOT / "datasets/common_genes.txt", "--output", out / "stability_four_method")
    run(py, "-m", "benchmark.paired_inference", "--results", out, "--output", out / "inference")
    print("Aggregate benchmark run complete:", out)

if __name__ == "__main__":
    main()
