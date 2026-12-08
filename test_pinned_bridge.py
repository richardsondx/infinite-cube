import math
import unittest
from pinned_bridge import linear,stationary,persistence_control
class PinnedBridge(unittest.TestCase):
    def test_one_midpoint_exact_first_variation(self):
        for L in (4,10,20):
            _,f=linear(L,1)
            self.assertAlmostEqual(f[1],2/(2+4*math.sin(math.pi/L)**2))
    def test_scaling_retention_linear_only(self):
        _, f=linear(512,64)
        self.assertAlmostEqual(f[64],1/math.cosh(math.pi/4),places=4)
    def test_repeated_survival_certificate(self):
        from fractions import Fraction as F
        r=persistence_control()
        self.assertGreater(F(r['bridge_bad_to_bad_probability']),F(99,100))
        self.assertLess(F(r['max_two_check']),F(3,4)**2)
        self.assertEqual(F(r['exact_S_norm']),F(169,250))
    def test_nonlinear_small_limit(self):
        for L,n in [(4,1),(8,2),(16,5)]:
            r=stationary(L,n,.005)
            self.assertLess(r['mode_error'],5e-6)
            self.assertTrue(r['midpoint_to_endpoint_max_plaquette_angle']>0)
if __name__=='__main__':unittest.main()
