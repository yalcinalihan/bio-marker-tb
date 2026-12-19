"""Synthetic tests of LOCO partitioning and selection; no R or clinical data."""
import tempfile
from pathlib import Path
from unittest import TestCase, main
import numpy as np
import pandas as pd
from models.glmnet import run_loco as loco

class LocoTests(TestCase):
    def setUp(self):
        rng = np.random.default_rng(123)
        self.data = {}
        for c in loco.COHORTS:
            y = np.repeat([0, 1] * 6, 2)
            groups = np.repeat(np.arange(12).astype(str), 2)
            ids = [f"{c}_{i}" for i in range(len(y))]
            X = rng.normal(size=(len(y), 55))
            X[:, 0] += y * 2
            self.data[c] = (pd.DataFrame(X, index=ids, columns=[str(i) for i in range(55)]),
                            y, groups, pd.DataFrame({"sample_id": ids}))

    def fake_panels(self, X, y, groups, folds):
        # Repeated raw group IDs across cohorts must remain independent.
        assert len(set(groups)) == 36
        assert len(X) == 72
        for tr, va in folds[0]["inner"]:
            assert len(tr) == 48 and len(va) == 24
            assert not set(groups[tr]) & set(groups[va])
            assert not set(X.index[tr]) & set(X.index[va])
        lookup = {}
        for part in ("o0", "o0i0", "o0i1", "o0i2"):
            for alpha in (1.0, 0.1, 0.25, 0.5, 0.75, 0.9):
                for k in (5, 10, 20, 50):
                    if k == 50:
                        continue  # deliberately infeasible
                    lookup[part, alpha, k] = pd.DataFrame(
                        dict(gene_index=np.arange(k), rank=np.arange(1,k+1),
                             gene=[str(i) for i in range(k)], lambda_ratio=0.1, path_nonzero=k))
        return lookup

    def test_pool_excludes_target(self):
        for target in loco.COHORTS:
            X, y, groups, sources, inner = loco.training_pool(self.data, target)
            self.assertNotIn(target, sources)
            self.assertTrue(set(X.index).isdisjoint(self.data[target][0].index))
            self.assertEqual(len(set(groups)), 36)
            self.assertEqual(len(inner), 3)

    def test_run_and_target_label_invariance(self):
        target = "brazil"
        with tempfile.TemporaryDirectory() as tmp:
            records = loco.run(self.data, [target], ["lasso","elastic_net"], tmp, self.fake_panels)
            self.assertEqual(len(records), 8)
            self.assertEqual(sum(r["status"]=="ok" for r in records), 6)
            self.assertTrue((Path(tmp)/"glmnet_loco_genes.csv").exists())
            X, y, g, meta = self.data[target]
            altered = dict(self.data)
            altered[target] = (X, 1-y, g, meta)
            flipped = loco.run(altered, [target], ["lasso","elastic_net"], tmp, self.fake_panels)
            for a,b in zip(records,flipped):
                for key in ("status","alpha","C","inner_macro_auroc"):
                    self.assertEqual(a.get(key),b.get(key))
                if a["status"]=="ok":
                    self.assertAlmostEqual(a["participant"]["auroc"]+b["participant"]["auroc"],1.0)

if __name__ == "__main__":
    main()
