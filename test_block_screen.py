from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import unittest

from block_screen import controls,grade,product_law


class BlockScreenTests(unittest.TestCase):
    def test_independent_spins_and_both_false_inferences(self):
        out=controls()
        self.assertEqual(out["product_transfer"]["bound"],"25/32")
        self.assertEqual(out["static_failure"]["true_slow_ratio"],"49/50")
        self.assertFalse(out["static_failure"]["static_passed"])
        self.assertFalse(out["dynamic_failure"]["screening_passed"])
        self.assertEqual(out["phase_split_disproof_control"]["selected_phase_excitation_transfer"],"1/2")

    def test_one_color_recovers_exact_product_norm(self):
        states,J=product_law(3,F(3,5))
        o=grade(dict(kind="exact-stationary-joint-law",states=states,joint=J,colors=[[0,1,2]],
                     rho_squared="9/25",factorization_K=1))
        self.assertEqual(o["certified_transfer_norm_squared_upper"],"9/25")
        self.assertFalse(o["universal_mass_gap_certificate"])

    def test_overlapping_cover_is_checked(self):
        states,J=product_law(3,F(1,2))
        o=grade(dict(kind="exact-stationary-joint-law",states=states,joint=J,
                     colors=[[0,1],[1,2]],rho_squared="1/4",factorization_K=1))
        self.assertTrue(o["overlapping_colors"])
        self.assertEqual(o["certified_transfer_norm_squared_upper"],"5/8")
        with self.assertRaises(ValueError):
            grade(dict(kind="exact-stationary-joint-law",states=states,joint=J,
                       colors=[[0,1,1],[1,2]],rho_squared="1/4",factorization_K=1))

    def test_relative_bound_checks_proof_reserve_only(self):
        states,J=product_law(2,F(3,5))
        o=grade(dict(kind="exact-stationary-joint-law",states=states,joint=J,colors=[[0,1]],
                     rho_squared="9/25",factorization_K=1,external_relative_ratio=["9/10","11/10"]))
        r=o["relative_transfer_if_supplied_bounds_verified"]
        self.assertEqual(r["retained_margin_factor"],"81/121")
        self.assertEqual(F(r["conditional_transfer_norm_squared_upper"]),1-F(16,25)*F(81,121))

    def test_rejects_float_tables_and_incomplete_cover(self):
        states,J=product_law(2,F(1,2))
        d=dict(kind="exact-stationary-joint-law",states=states,joint=J,colors=[[0,1]],
               rho_squared="1/4",factorization_K=1)
        bad={**d,"colors":[[0]]}
        with self.assertRaises(ValueError):
            grade(bad)
        J[0][0]=float(J[0][0])
        with self.assertRaises(ValueError):
            grade(d)

    def test_cli_electric_anchor(self):
        r=subprocess.check_output([sys.executable,"infinite_cube.py","block-screen","--control"],
                 cwd=Path(__file__).parent,text=True)
        data=json.loads(r)
        self.assertEqual(len(data["electric_Wilson_anchor"]["bounds"]),4)
        self.assertEqual(data["interacting_square_Wilson_anchor"]["electric_heat_kernel_sup_deviation_upper"],"13001/256000")
        self.assertLess(F(data["interacting_square_Wilson_anchor"]["screening_norm_squared_upper"]),F(1,3))
        self.assertGreater(F(data["interacting_square_Wilson_anchor"]["two_touching_plaquettes"]
                                  ["minorization_lower_rounded_down"]),F(7,10))
        self.assertLess(F(data["electric_Wilson_anchor"]["bounds"][-1]["product_screening_squared_upper"]),F(1,10))
