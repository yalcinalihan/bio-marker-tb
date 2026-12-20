import tempfile
import unittest
from pathlib import Path
import pandas as pd
from benchmark.compare_results import combine, METHODS

class ComparisonTests(unittest.TestCase):
    def test_complete_case_and_missing(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            folder=root/"matched"
            folder.mkdir()
            rows=[dict(cohort="acs",method=m,panel_size=5,complete=True,
                       completed_folds=5,auroc=.8,ap=.7,sensitivity=.6,specificity=.9)
                  for m in METHODS]
            pd.DataFrame(rows[:2]).to_csv(folder/"glmnet_matched_summary.csv",index=False)
            pd.DataFrame(rows[2:3]).to_csv(folder/"limma_matched_summary.csv",index=False)
            table,comparison,means=combine(root,"matched")
            self.assertEqual(len(table),64)
            self.assertEqual(int(means.loc[5,"matched_configurations"]),0)
            self.assertEqual(int(table.status.eq("not_available").sum()),61)
            pd.DataFrame(rows[3:]).to_csv(folder/"random_forest_matched_summary.csv",index=False)
            _,_,means=combine(root,"matched")
            self.assertEqual(int(means.loc[5,"matched_configurations"]),1)
            self.assertAlmostEqual(means.loc[5,"lasso"],.8)

    def test_duplicate_config_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            folder=root/"loco"
            folder.mkdir()
            row=dict(target="acs",method="lasso",panel_size=5,status="ok",
                     auroc=.8,ap=.7,sensitivity=.6,specificity=.9)
            pd.DataFrame([row,row]).to_csv(folder/"glmnet_loco_summary.csv",index=False)
            with self.assertRaises(ValueError):
                combine(root,"loco")

if __name__=="__main__":
    unittest.main()
