"""Synthetic tests for gene-scoring runners (limma / random_forest) without clinical data."""
import importlib.util
import tempfile
from pathlib import Path
from unittest import TestCase, main
import numpy as np
import pandas as pd

from benchmark import scoring_runner as sr

ROOT = Path(__file__).resolve().parents[1]


def _load_rf_module():
    spec = importlib.util.spec_from_file_location(
        "random_forest_mod", ROOT / "models/random-forest/random_forest.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class ScoringRunnerTests(TestCase):
    def setUp(self):
        rng = np.random.default_rng(7)
        self.data = {}
        for c in ("acs", "gc6_74", "leicester", "brazil"):
            # 20 participants (10 pos, 10 neg), 2 visits each -> 40 samples
            y = np.repeat([0, 1] * 10, 2)
            groups = np.repeat(np.arange(20).astype(str), 2)
            ids = [f"{c}_{i}" for i in range(len(y))]
            X = rng.normal(size=(len(y), 60))
            X[:, 0] += y * 3.0
            X[:, 1] -= y * 2.5
            self.data[c] = (
                pd.DataFrame(X, index=ids, columns=[f"G{i:03d}" for i in range(60)]),
                y,
                groups,
                pd.DataFrame({"sample_id": ids}),
            )

    def _fake_fitter(self, X, y, groups, folds, panel_sizes=sr.PANEL_SIZES):
        lookup = {}
        genes = X.columns.to_numpy()
        for f in folds:
            fid = f["fold"]
            parts = [(f"o{fid}", f["train"])] + [
                (f"o{fid}i{j}", tr) for j, (tr, _) in enumerate(f["inner"])
            ]
            for name, tr in parts:
                assert set(y[tr]) == {0, 1}
                for k in panel_sizes:
                    if k == 50:
                        continue  # deliberately test infeasible panel handling
                    ids = np.arange(k, dtype=int)
                    lookup[(name, k)] = pd.DataFrame({
                        "part": name,
                        "k": k,
                        "rank": np.arange(1, k + 1, dtype=int),
                        "gene_index": ids,
                        "gene": genes[ids],
                        "score": np.linspace(5.0, 1.0, k),
                    })
        return lookup

    def test_matched_cross_cohort_and_loco(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            m_rec = sr.run_matched("limma", self._fake_fitter, ["acs"], tmp / "m", data=self.data)
            self.assertEqual(len(m_rec), 4)
            self.assertTrue(m_rec[0]["complete"])
            self.assertFalse(m_rec[3]["complete"])
            self.assertTrue((tmp / "m/limma_matched_genes.csv").exists())

            c_rec = sr.run_cross_cohort("limma", self._fake_fitter, ["acs"], tmp / "c", data=self.data)
            self.assertEqual(len(c_rec), 12)  # 3 targets x 4 panel sizes
            self.assertEqual(sum(r["status"] == "ok" for r in c_rec), 9)
            self.assertTrue((tmp / "c/limma_cross_cohort_genes.csv").exists())

            l_rec = sr.run_loco("limma", self._fake_fitter, ["brazil"], tmp / "l", data=self.data)
            self.assertEqual(len(l_rec), 4)
            self.assertEqual(sum(r["status"] == "ok" for r in l_rec), 3)
            self.assertTrue((tmp / "l/limma_loco_genes.csv").exists())

            # Target label invariance: flipping target labels leaves training choices identical
            # and flips AUROC to 1 - AUROC.
            X, y, g, meta = self.data["brazil"]
            altered = dict(self.data)
            altered["brazil"] = (X, 1 - y, g, meta)
            flipped = sr.run_loco("limma", self._fake_fitter, ["brazil"], tmp / "l2", data=altered)
            for a, b in zip(l_rec, flipped):
                for key in ("status", "C", "inner_macro_auroc"):
                    self.assertEqual(a.get(key), b.get(key))
                if a["status"] == "ok":
                    self.assertAlmostEqual(a["participant"]["auroc"] + b["participant"]["auroc"], 1.0)

    def test_random_forest_fitter_reproducible_and_finds_signal(self):
        rf_mod = _load_rf_module()
        fitter = rf_mod.make_panel_fitter(n_estimators=50, seed=42, n_jobs=1)
        X, y, groups, _ = self.data["acs"]
        folds = [{"fold": 0, "train": np.arange(len(y)), "inner": []}]
        p1 = fitter(X, y, groups, folds, panel_sizes=(5, 10))
        p2 = fitter(X, y, groups, folds, panel_sizes=(5, 10))
        self.assertIn(("o0", 5), p1)
        self.assertEqual(p1[("o0", 5)].gene.tolist(), p2[("o0", 5)].gene.tolist())
        self.assertIn("G000", set(p1[("o0", 5)].gene))
        self.assertTrue((p1[("o0", 10)].score > 0).all())


if __name__ == "__main__":
    main()

