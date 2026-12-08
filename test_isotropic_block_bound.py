from fractions import Fraction as F
import json
import math
import subprocess
import sys
import unittest

from isotropic_block_bound import certificate, shear_control


class IsotropicBlockBound(unittest.TestCase):
    def test_exp_tail_and_repetition(self):
        out = certificate(64, 64, "1/64", windows=3)
        self.assertEqual(out["physical_cube_side"], "1")
        self.assertEqual(out["minimum_bridge_duration"], "33/32")
        self.assertGreaterEqual(F(out["single_window_exp_negative_exponent"]),
                                out["internal_plaquettes"])
        self.assertEqual(F(out["all_bad_disjoint_windows_exp_negative_exponent"]),
                         3 * F(out["single_window_exp_negative_exponent"]))
        self.assertFalse(out["is_mass_gap_certificate"])

    def test_count_geometries(self):
        out = certificate(1, 1, 1)
        self.assertEqual(out["internal_plaquettes"], 24)
        self.assertEqual(out["crossing_plaquettes"], 96)
        self.assertEqual(out["tree_gauge_free_links"], 17)

    def test_adversarial_boundary_penalty(self):
        self.assertFalse(certificate(128, 4, 1)["upper_bound_nontrivial"])
        self.assertTrue(certificate(1, 4, 1)["bad_event_impossible"])
        with self.assertRaises(ValueError):
            certificate(8, 32, 0)

    def test_contractible_shear(self):
        for r in (1, 2, 4, 64, 256, 1024):
            out = shear_control(r)
            self.assertEqual(out["normalized_loop_trace_exact"], "0")
            self.assertLess(out["maximum_plaquette_deficit_numeric"],
                            float(F(out["maximum_plaquette_deficit_upper_exact"])))
            angles = [math.pi / (2*r)*math.sin(2*math.pi*j/(4*r))
                      for j in range(4*r + 1)]
            deficits = [2 * math.sin((b-a)/2)**2 for a,b in zip(angles, angles[1:])]
            self.assertAlmostEqual(max(deficits), out["maximum_plaquette_deficit_numeric"])
            self.assertAlmostEqual(math.cos(r*(angles[r]-angles[0])), 0)

    def test_main_entry(self):
        ans = subprocess.check_output([sys.executable, "infinite_cube.py",
                                       "isotropic-block-bound", "--beta", "64",
                                       "--cells", "64", "--spacing", "1/64",
                                       "--shear-loop-side", "64"], text=True)
        self.assertEqual(json.loads(ans)["shear_control"]["normalized_loop_trace_exact"], "0")


if __name__ == "__main__":
    unittest.main()
