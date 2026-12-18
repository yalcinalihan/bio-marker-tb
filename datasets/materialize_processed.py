"""Reassemble byte-identical benchmark matrices and verify their SHA-256 checksums."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

def sha256(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()

def materialize(root):
    manifest = json.loads((root / "expression_manifest.json").read_text())
    for cohort, entry in manifest.items():
        folder = root / cohort
        output = folder / entry["filename"]
        if not output.exists() and entry["parts"]:
            temp = output.with_suffix(output.suffix + ".tmp")
            with temp.open("wb") as dst:
                for part in entry["parts"]:
                    with (folder / part).open("rb") as src:
                        shutil.copyfileobj(src, dst)
            if temp.stat().st_size != entry["bytes"] or sha256(temp) != entry["sha256"]:
                temp.unlink()
                raise ValueError(f"Reassembly failed integrity check: {cohort}")
            temp.replace(output)
        if output.stat().st_size != entry["bytes"] or sha256(output) != entry["sha256"]:
            raise ValueError(f"Invalid expression matrix: {cohort}")
        print(f"{cohort}: verified {output}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parents[1] / "data/processed")
    materialize(parser.parse_args().data_dir)
