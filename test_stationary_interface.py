import unittest
import numpy as np

from interface_variance import geometry
from stationary_interface import experiment, visible_columns


class StationaryInterface(unittest.TestCase):
    def test_predictor_visibility(self):
        words,_,masks=geometry((2,4,2,2),(2,2,2,2),1)
        self.assertEqual(visible_columns(words,masks[0]),[1])
        self.assertEqual(visible_columns(words,masks[1]),[])
        self.assertEqual(visible_columns(words,np.logical_or.reduce(masks)),[])

    def test_haar_diagnostic_stays_distinct_from_external_enclosure(self):
        from interface_gram import certify
        r=experiment(shape=(2,4,2,2),block=(2,2,2,2),width=1,beta=0,seed=59,
                     samples=8,burn=1,thin=1,horizons=(1,2),frozen=(1,1,-.5))
        self.assertEqual(len(r["horizons"]),2)
        self.assertTrue(r["candidate_was_supplied"])
        self.assertGreater(r["horizons"][0]["frozen_direction"]["G_upper"],0)
        self.assertFalse(r["equilibration_certified"])
        self.assertEqual(certify(r,"1/10")["status"],"uncertified")

    def test_exact_one_start_energy_in_abstract_positive_chain(self):
        # Symmetric two-state P has nonconstant eigenvalue 1/2 and equilibrium 1/2,1/2.
        from fractions import Fraction as F
        v=F(1)
        e=[v*(1-F(1,2)**k) for k in (1,3,9)]
        self.assertEqual(e[0],F(1,2))
        self.assertLess(e[0],e[1]);self.assertLess(e[1],e[2]);self.assertLess(e[2],v)
