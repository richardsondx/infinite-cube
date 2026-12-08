from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import unittest

from vacuum_audit import controls,finite_period_twins,grading,reserve,seam_log_bounds


class VacuumAuditTests(unittest.TestCase):
    def test_finite_periods_same_but_vacuum_differs(self):
        for periods in ((2,),(2,3),(2,3,5,7)):
            t=finite_period_twins(periods)
            self.assertEqual(t["exact_periodic_tests"],4*len(periods))
            self.assertEqual(t["selected_vacuum_covariances_lag_1"],["1/2","0"])
            self.assertTrue(t["same_partition_functions"])

    def test_error_budget_must_include_remaining_arc(self):
        pL=F(99,100); q=F(3,4)
        e0,et,e=reserve(pL,F(1,2),F(1),q)
        self.assertEqual((e0,et,e),(F(3,50),F(21,20),F(219,200)))
        tight=reserve(pL,pL,F(1),q)[2]
        self.assertLess(tight,e)

    def test_input_gate_and_positive_reference_required(self):
        with self.assertRaises(ValueError):
            grading({"kind":"empirical-collective-wilson"})
        data={"kind":"externally-enclosed-periodic-wilson","description":"test","period_steps":16,
              "lag_steps":3,"purity_lower_period":"1","purity_lower_arc":"1","probe_sup_upper":"1",
              "q":"1/2","periodic_reference":["0","1/8"],"periodic_lagged":["-1","-1/2"]}
        self.assertEqual(grading(data)["if_all_input_bounds_valid"],"unresolved")
        self.assertEqual(controls()["purity_control"]["if_all_input_bounds_valid"],
                         "positive frozen-direction contrast")

    def test_seam_bounds_are_conservative_and_reject_bad_order(self):
        d={"kind":"externally-enclosed-seam-response","nodes":[[0,"-1/4","-1/4"],
            ["1/2","-1/8","-1/8"],[1,0,0]]}
        x=seam_log_bounds(d)
        self.assertEqual(x["log_purity_interval"],["-3/16","-1/16"])
        self.assertEqual(x["purity_lower_exact"],"13/16")
        d["nodes"][1]=["1/2","-2","-2"]
        with self.assertRaises(ValueError):
            seam_log_bounds(d)

    def test_electric_square_recovers_known_contrast_and_tail(self):
        root=Path(__file__).resolve().parent
        r=subprocess.check_output([sys.executable,"research/fine-transport/electric_vacuum.py"],
                                   cwd=root,text=True)
        result=json.loads(r)
        self.assertTrue(result["infinite_spin_tail_included"])
        self.assertGreater(result["vacuum_contrast_interval_display"][0],0)
        self.assertGreater(result["rigorous_purity_lower_full_display"],.999)

    def test_cli_exact_controls(self):
        root=Path(__file__).resolve().parent
        r=subprocess.check_output([sys.executable,"infinite_cube.py","vacuum-audit","--control"],cwd=root,text=True)
        self.assertFalse(json.loads(r)["purity_control"]["mass_gap_certificate"])
