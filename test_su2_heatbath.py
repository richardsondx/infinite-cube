import unittest
import numpy as np
from scipy.special import ive
from su2_heatbath import SU2Heatbath, quaternion, su2


class SU2HeatbathTests(unittest.TestCase):
    def test_quaternion_moments_and_unitarity_both_branches(self):
        rng=np.random.default_rng(161)
        for b in (0.,.5,2.,8.,64.):
            v=quaternion(rng,np.full(16000,b))
            self.assertTrue(np.allclose(np.sum(v*v,axis=1),1))
            mean=0. if b==0 else ive(2,b)/ive(1,b)
            self.assertLess(abs(v[:,0].mean()-mean),.018)
            self.assertTrue(np.allclose(v[:,1:].mean(axis=0),0,atol=.018))
            u=su2(v[:200])
            self.assertTrue(np.allclose(np.linalg.det(u),1))
            self.assertTrue(np.allclose(u@u.swapaxes(-1,-2).conj(),np.eye(2)))

    def test_updates_seed_and_both_wilson_couplings(self):
        kw=dict(beta_temporal=2.,beta_spatial=0.,hot=True)
        a=SU2Heatbath("SU2",(4,2,2,2),2.,24,**kw)
        b=SU2Heatbath("SU2",(4,2,2,2),2.,24,**kw)
        initial=a.links.copy()
        a.sweep();b.sweep()
        self.assertTrue(np.array_equal(a.links,b.links))
        self.assertFalse(np.array_equal(a.links,initial))
        self.assertTrue(np.allclose(np.linalg.det(a.links),1))
        with self.assertRaises(ValueError):
            SU2Heatbath("SU3",(2,2,2,2))

    def test_zero_coupling_update_ignores_previous_state(self):
        a=SU2Heatbath("SU2",(2,2,2,2),0.,16,hot=False)
        b=SU2Heatbath("SU2",(2,2,2,2),0.,16,hot=True)
        # Use same stream only for the update, not initialization.
        a.rng=np.random.default_rng(9);b.rng=np.random.default_rng(9)
        a.sweep();b.sweep()
        self.assertTrue(np.array_equal(a.links,b.links))
