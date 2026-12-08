import unittest
from fractions import Fraction as F
from rare_bridge import cluster,rare_model,cap_quad
class TestRareBridge(unittest.TestCase):
    def test_exact_all_size_envelope(self):
        for n in [1,12,13,14,32,500,2000]:
            r=cluster(n)
            self.assertTrue(r["exact_cluster_at_most_2_to_minus_m"])
            self.assertTrue(r["uniform_2_to_minus_m_for_all_positive_sizes"])
            self.assertEqual(r["private_link_count_lower"],(n+12)//13)
        self.assertFalse(cluster(50,F(1,2))["uniform_2_to_minus_m_for_all_positive_sizes"])
    def test_rare_but_slow_is_exact(self):
        p,h=F(1,10**30),F(1,10**20)
        r=rare_model(p,h)
        self.assertEqual(F(r["bad_region_mass_of_slow_state"]),1-p)
        self.assertEqual(F(r["slow_eigenvalue"]),1-h)
    def test_conditional_quad_haar_and_tilt(self):
        from math import sin,pi
        r=.5
        self.assertAlmostEqual(cap_quad(0,0,1,r),(r-sin(2*r)/2)/pi,places=13)
        self.assertGreater(cap_quad(60,60,1,r),cap_quad(60,60,-1,r))
if __name__=='__main__':unittest.main()
