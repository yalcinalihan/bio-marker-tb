import unittest
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score
from benchmark.paired_inference import auc_rows, ap_rows, holm, inference, verify_metrics
class PairedInferenceTests(unittest.TestCase):
    def test_vectorized_ties(self):
        y=np.array([[0,1,1,0,1],[1,0,0,1,0]])
        p=np.array([[.2,.2,.8,.9,.8],[.5,.5,.4,.1,.1]])
        np.testing.assert_allclose(auc_rows(y,p),[roc_auc_score(a,b) for a,b in zip(y,p)])
        np.testing.assert_allclose(ap_rows(y,p),[average_precision_score(a,b) for a,b in zip(y,p)])
    def test_identical_predictions(self):
        y=np.array([0,1,0,1,0,1]); p=np.array([.2,.8,.4,.2,.6,.9])
        _,pairs=inference(y,{"a":p,"b":p},n_boot=40,n_perm=50)
        for r in pairs:
            self.assertEqual((r["difference"],r["ci_low"],r["ci_high"]),(0,0,0))
        self.assertEqual(pairs[0]["p_raw"],1)
    def test_holm(self):
        np.testing.assert_allclose(holm([.04,.01,.03]),[.06,.03,.06])
    def test_metric_validation(self):
        y=[0,1]; p=[.1,.9]
        with self.assertRaises(ValueError):
            verify_metrics(y,p,dict(auroc=.5))
if __name__=="__main__":unittest.main()
