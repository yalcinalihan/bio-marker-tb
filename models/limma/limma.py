"""Training-only limma gene scoring via Bioconductor limma (R)."""
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd

from benchmark.scoring_runner import PANEL_SIZES

METHOD = "limma"


def get_panels(X, y, groups, folds, panel_sizes=PANEL_SIZES):
    """Rank genes on each training partition with weighted limma |t| moderated statistics."""
    parts = []
    for f in folds:
        fold_id = f["fold"]
        partitions = [(f"o{fold_id}", f["train"])] + [
            (f"o{fold_id}i{j}", tr) for j, (tr, _) in enumerate(f["inner"])
        ]
        for name, indices in partitions:
            parts.extend({"part": name, "row": int(i)} for i in indices)

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        np.asarray(X, dtype="<f8", order="C").tofile(td / "x.bin")
        (td / "genes.txt").write_text("\n".join(X.columns) + "\n")
        pd.DataFrame({"label": y, "group": groups}).to_csv(td / "meta.csv", index=False)
        pd.DataFrame(parts).to_csv(td / "parts.csv", index=False)
        subprocess.run(
            ["Rscript", str(Path(__file__).with_name("fit_limma.R")), str(td), ",".join(map(str, panel_sizes))],
            check=True,
        )
        panels = pd.read_csv(td / "panels.csv", dtype={"gene": str, "part": str})

    lookup = {}
    cols = X.columns.to_numpy()
    for (part, k), g in panels.groupby(["part", "k"]):
        g = g.sort_values("rank")
        k = int(k)
        assert len(g) == k and g.gene_index.nunique() == k
        assert np.array_equal(cols[g.gene_index.to_numpy(dtype=int)], g.gene.to_numpy())
        lookup[(part, k)] = g
    return lookup

