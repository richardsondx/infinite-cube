import unittest
import numpy as np
from word_study import chain_matrices,centered_matrix_mean,heldout,run_word_study

class WordStudy(unittest.TestCase):
    def test_full_lag_matrices_and_cross_chain_centering(self):
        X=np.array([[1,-1],[2,2],[3,5],[4,-2]])
        mats=chain_matrices(X,(0,1,2))
        np.testing.assert_array_equal(mats[1],X.T@np.roll(X,-1,axis=0)/4)
        means=np.array([[1,0],[0,2]])
        actual=centered_matrix_mean(means,np.stack([mats,mats]))
        center=np.array([[0,1],[1,0]])
        np.testing.assert_allclose(actual[1],(mats[1]+mats[1].T)/2-center)
    def test_fixed_direction_selection(self):
        train=np.array([np.eye(2),np.eye(2),np.diag([.5,.7])])
        test=np.array([np.eye(2),np.eye(2),np.diag([.6,.4])])
        h=heldout(train,test,(np.zeros((3,2)),np.stack([test]*3)))
        self.assertAlmostEqual(h['train_max_generalized_rayleigh'],.7)
        self.assertAlmostEqual(h['holdout_ratio'],.4)
        self.assertIn('not a certificate',h['status'])
    def test_honest_real_regulator_smoke(self):
        for g in ('SU2','SU3'):
            a=run_word_study(group=g,shape=(8,4,4,4),prefilter=.25,tau=.5,spacing=.25,sweeps=2,burn=1,thin=1,count=3)
            self.assertEqual(a['time_lags_sites'],[0,2,4])
            self.assertEqual(a['physical_lags'],[0,.5,1.])
            self.assertEqual(len(a['G0']),len(a['word_labels']))
            np.testing.assert_allclose(a['G0'],np.asarray(a['G0']).T)
            self.assertIn('no physical mass gap',a['verdict'])
if __name__=='__main__':unittest.main()

class RelativeMargin(unittest.TestCase):
    def test_exact_relative_reserve_on_singular_pair(self):
        from gram_audit import audit_exact
        g={"G0":[[1,1],[1,1]],"Gtau":[["1/2","1/2"],["1/2","1/2"]],
           "relative_errors":{"G0":"1/10","Gtau":"1/20"}}
        a=audit_exact(g,"3/4")
        self.assertEqual(a["relative_margin"]["required_reserved_margin"],"1/8")
        self.assertTrue(a["relative_margin"]["transfers_if_error_premises_proved"])
        g["relative_errors"]["Gtau"]="1/4"
        b=audit_exact(g,"3/4")
        self.assertTrue(b["comparison_certified"])
        self.assertFalse(b["relative_margin"]["transfers_if_error_premises_proved"])

class DirectionalWordStudy(unittest.TestCase):
    def test_separate_axes_and_betas(self):
        a=run_word_study(group="SU2",shape=(8,4,4,4),prefilter=.25,tau=.5,spacing=.25,spacing_spatial=1,
                         beta_temporal=4,beta_spatial=2**-22,sweeps=2,burn=1,thin=1,count=3)
        self.assertEqual(a["physical_extents"],[2,4,4,4])
        self.assertEqual(a["physical_lags"],[0,.5,1])
        self.assertEqual(a["beta_temporal"],4)
        self.assertEqual(a["beta_spatial"],2**-22)
        self.assertIsNone(a["beta"])
