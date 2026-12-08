import unittest
from fractions import Fraction as F
from random_lag_bound import volume_envelope,certificate

class RandomLagBounds(unittest.TestCase):
    def test_volume_growth_envelope(self):
        A=volume_envelope(4)
        first=sum(12*(2*k+3)**3*F(4,5)**k for k in range(100))
        self.assertLess(first,A)
        self.assertEqual(volume_envelope(8),2*A)
    def test_exact_wait_and_stationary_margin(self):
        a=certificate()
        j=a['physical_observation_window'][0]
        self.assertLessEqual(a['mixing_error_upper_display'],.125)
        self.assertLess(F(a['stationary_probability_upper_exact']),F(33,64))
        self.assertLess(F(a['weighted_influence_per_block_upper']),F(1,2))
        with self.assertRaises(ValueError):certificate(4,j-1)
if __name__=='__main__':unittest.main()
