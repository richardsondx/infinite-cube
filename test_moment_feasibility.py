from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import subprocess
import sys
import unittest

from moment_feasibility import feasibility
from spectral_ledger import doubling, grade_moments, plaquette

ROOT = Path(__file__).resolve().parent
spec = spec_from_file_location("hankel", ROOT / "research/long-time-trace/hankel_check.py")
hankel = module_from_spec(spec)
spec.loader.exec_module(hankel)


def manifest(values, raw=False):
    return {"kind": "externally-enclosed-same-witness-moments" if raw else
                    "externally-bounded-filtered-moments",
            "basis_description": "synthetic", "provenance": "synthetic",
            "intervals": [[str(v), str(v)] for v in values]}


class MomentTests(unittest.TestCase):
    def test_impossible_monotone_moments(self):
        vals = [1, "1/2", "1/4", "6/25"]
        for out in (hankel.check(manifest(vals, True), "9/10", 0),
                    grade_moments(manifest(vals), F(9, 10))):
            self.assertEqual(out["status"], "infeasible_moment_data")
            self.assertLess(F(out["quadratic_upper"]), 0)
            self.assertNotIn("filtered_band_mass_lower", out)

    def test_both_parities_and_extra_entries(self):
        for vals in ([1, "1/2", "1/8"], [1, "1/2", "3/4"],
                     [1, "1/2", "1/4", "1/8", "1/10"]):
            out = grade_moments(manifest(vals), F(1, 3))
            self.assertEqual(out["status"], "infeasible_moment_data")
        self.assertEqual(hankel.check(manifest(vals, True), "1/3", 0)["status"],
                         "infeasible_moment_data")

    def test_uncertain_box_and_shared_candidate(self):
        data = manifest([1, "1/2", "1/4", "1/8"], True)
        data["intervals"][-1] = ["1/8", "1/4"]
        self.assertEqual(hankel.check(data, "1/3", 0)["status"],
                         "moment_feasibility_unresolved")
        data["feasible_point"] = [1, "1/2", "1/4", "1/8"]
        self.assertEqual(hankel.check(data, "1/3", 0)["status"],
                         "conditional_spectral_witness")
        data["feasible_point"][-1] = "1/16"
        with self.assertRaises(ValueError):
            hankel.check(data, "1/3", 0)

    def test_interval_separation(self):
        data = manifest([1, "1/2", "1/4", "6/25"], True)
        data["intervals"][-1] = ["23/100", "1/4"]
        self.assertEqual(hankel.check(data, "9/10", 0)["status"], "infeasible_moment_data")

    def test_endpoint_and_rank_deficiency(self):
        for n in range(2, 9):
            for x in [F(0), F(1), F(1, 2)]:
                box = [(x**k, x**k) for k in range(n)]
                self.assertEqual(feasibility(box)["status"], "feasible")
                self.assertEqual(feasibility(box, filtered=True)["status"] == "feasible",
                                 x == F(1, 2))
        self.assertEqual(hankel.control()["status"], "conditional_spectral_witness")

    def test_gapped_and_gapless(self):
        # Density 3(1-x)^2 reaches x=1 and admits a finite unfiltered measure.
        data = manifest([F(6, (k+1)*(k+2)*(k+3)) for k in range(17)])
        self.assertEqual(doubling(data, F(1), F(1))["status"], "proposed_global_bound_refuted")
        out = doubling(data, F(6), F(8))
        self.assertEqual(out["status"], "no_strict_margin")
        self.assertFalse(out["can_certify_gap_from_finite_moments"])
        pure = manifest([F(1, 2)**k for k in range(5)])
        self.assertEqual(doubling(pure, F(2), F(2))["status"], "no_strict_margin")
        with self.assertRaises(ValueError):
            doubling(pure, F(1, 2), F(1))

    def test_wilson_electric_channel(self):
        lo, hi = map(F, plaquette(F(2), 8)["transfer_eigenvalue_interval"])
        data = manifest([lo**k for k in range(5)])
        data.update(basis_description="SU(2) electric plaquette at b=2",
                    intervals=[[str(lo**k), str(hi**k)] for k in range(5)],
                    feasible_point=[str(lo**k) for k in range(5)])
        # The one-eigenvalue law saturates R=1. Independent enclosures lose equality.
        self.assertEqual(doubling(data, F(1), F(1))["status"], "prefix_unresolved")
        out = doubling(data, F(2), F(1))
        self.assertEqual(out["status"], "conditional_tail_margin")
        self.assertEqual(F(out["scaled_anchor_upper"]), 2*hi**4)
        self.assertLess(2*hi**4, F(1, 300000))

    def test_search_improves_with_degree(self):
        data = json.loads((ROOT / "examples/hankel-uniform.json").read_text())
        thresholds = [F(hankel.search(data, d, 10)["transfer_threshold"]) for d in range(3)]
        self.assertTrue(thresholds[0] < thresholds[1] < thresholds[2])
        self.assertEqual(thresholds[2], F(721, 1024))
        out = hankel.search(manifest([1]*4, True), 0, 6)
        self.assertEqual(out["status"], "no_strict_witness")
        self.assertFalse(out["spectral_upper_bound_verified"])

    def test_cli(self):
        out = json.loads(subprocess.check_output(
            [sys.executable, "infinite_cube.py", "spectral-ledger", "doubling",
             "examples/doubling.json", "--A", "2", "--B", "1"], cwd=ROOT))
        self.assertEqual(out["status"], "conditional_tail_margin")
        self.assertEqual(out["scaled_anchor_upper"], "17/256")
        self.assertFalse(out["all_scale_bound_verified"])
