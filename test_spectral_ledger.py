from fractions import Fraction as F
from pathlib import Path
import json
import subprocess
import sys
import unittest

from spectral_ledger import bessel_interval, finite_twins, grade_moments, plaquette, tail_moment


class SpectralLedger(unittest.TestCase):
    def test_twin_controls_match_opposite_edges(self):
        self.assertEqual(tail_moment(0),1)
        self.assertEqual(tail_moment(1),F(109,124))
        for depth in (1,4,12,24):
            out=finite_twins(depth)
            self.assertTrue(out["matching_exact"])
            self.assertGreater(F(out["first_unmatched_delta"]),0)
            self.assertEqual((out["gapped_radius"],out["gapless_radius"]),("2","1"))

    def test_rational_plaquette_enclosure_refines(self):
        a,b=map(F,plaquette(F(2),8)["transfer_eigenvalue_interval"])
        c,d=map(F,plaquette(F(2),16)["transfer_eigenvalue_interval"])
        self.assertLessEqual(a,c)
        self.assertLess(c,d)
        self.assertLessEqual(d,b)
        self.assertTrue(a>0 and b<1)
        self.assertGreater(c,F(3519,100000))
        self.assertLess(d,F(3520,100000))
        with self.assertRaises(ValueError):
            bessel_interval(1,F(64),2)

    def test_witness_requires_strict_margin_and_declared_bounds(self):
        inp={"kind":"externally-bounded-filtered-moments","basis_description":"analytic diagonal test",
             "intervals":[["1/16","1/16"],["7/128","7/128"]]}
        self.assertTrue(grade_moments(inp,F(3,4))["support_above_q_if_input_valid"])
        self.assertFalse(grade_moments(inp,F(7,8))["support_above_q_if_input_valid"])
        self.assertFalse(grade_moments(inp,F(7,8))["can_certify_gap_from_finite_moments"])
        inp["kind"]="empirical-monte-carlo"
        with self.assertRaises(ValueError):
            grade_moments(inp,F(3,4))

    def test_cli(self):
        top=Path(__file__).resolve().parent
        out=subprocess.check_output([sys.executable,"infinite_cube.py","spectral-ledger",
                                     "twins","--depth","4"],text=True,cwd=top)
        self.assertEqual(json.loads(out)["matched_moments_inclusive"],[0,4])
