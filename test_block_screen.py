from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import unittest

from block_screen import controls,grade,product_law


class BlockScreenTests(unittest.TestCase):
    def test_collective_mode_and_multiple_stationary_states(self):
        path = Path(__file__).parent / "examples/collective-slow.json"
        data = json.loads(path.read_text())
        result = grade(data)["positive_energy_test"]
        self.assertEqual(result["transfer_quotient"], "49/50")
        self.assertEqual(result["normalized_defect"], "1/50")
        self.assertEqual(result["norm_squared"], "1")
        data["positive_energy_q"] = "49/50"
        self.assertTrue(grade(data)["positive_energy_test"]["all_nonstationary_ratios_at_most_q"])
        data["joint"] = [["1/4" if i == j else 0 for j in range(4)] for i in range(4)]
        result = grade(data)["positive_energy_test"]
        self.assertFalse(result["nonstationary_space_nonzero"])
        self.assertNotIn("state_values", result)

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

    def test_paired_separator_controls_through_cli(self):
        data=json.loads(subprocess.check_output(
            [sys.executable,"infinite_cube.py","block-screen","--separator-control"],
            cwd=Path(__file__).parent,text=True))
        good, leak, frozen, copy, parity=(data[k] for k in (
            "healthy","separator_leakage","future_recovers_state","separator_copies_state",
            "collective_parity_leakage"))
        self.assertEqual(good["certified_variance_floor_via_separator"],"1/4")
        self.assertEqual(leak["probes"][0]["retained_fraction"],"1/100")
        self.assertEqual(leak["probes"][0]["screening_fraction"],"1")
        self.assertIsNone(leak["certified_variance_floor_via_separator"])
        self.assertIn("negative_witness",leak["retention"])
        self.assertFalse(frozen["screening_given_separator"]["psd"])
        self.assertTrue(copy["screening_given_separator_vacuous"])
        self.assertIsNone(copy["probes"][0]["screening_fraction"])
        self.assertFalse(parity["retention"]["psd"])
        self.assertTrue(parity["direct_full_future_at_product_floor"]["psd"])
        self.assertEqual([p["retained_fraction"] for p in parity["probes"]],["1","1","0"])

    def test_separator_manifest_and_invalid_inputs(self):
        from block_screen import separator_audit
        from decimal import Decimal
        from tempfile import TemporaryDirectory
        d=dict(kind="exact-separator-joint-law", atoms=[[0,0,0,0,"1/2"],[1,0,0,0,"1/2"]],
               retention_floor="1",screening_floor="1")
        with TemporaryDirectory() as temp:
            path=Path(temp)/"test.json"
            path.write_text(json.dumps(d))
            result=json.loads(subprocess.check_output([sys.executable,"infinite_cube.py","block-screen",str(path)],
                              cwd=Path(__file__).parent,text=True))
            self.assertEqual(result["certified_variance_floor_via_separator"],"1")
            path.write_text(json.dumps({**d,"retention_floor":0.5}))
            bad=subprocess.run([sys.executable,"infinite_cube.py","block-screen",str(path)],
                               cwd=Path(__file__).parent,text=True,capture_output=True)
            self.assertNotEqual(bad.returncode,0)
            self.assertIn("quoted exact rationals",bad.stderr)
        for bad in (
            {**d,"kind":"sample"},
            {**d,"retention_floor":0},
            {**d,"atoms":[[0,0,0,0,Decimal("0.5")],[1,0,0,0,"1/2"]]},
            {**d,"atoms":[[0,0,0,0,"1/3"],[0,1,0,0,"1/3"],[1,0,0,0,"1/3"]]},
        ):
            with self.assertRaises(ValueError):
                separator_audit(bad)

    def test_transmitted_controls_and_averaged_gate_through_cli(self):
        data=json.loads(subprocess.check_output(
            [sys.executable,"infinite_cube.py","block-screen","--transmitted-control"],
            cwd=Path(__file__).parent,text=True))
        sharp,collider,avg=(data[k] for k in ("sharpness","collider","averaged_not_uniform"))
        self.assertEqual(sharp["actual_rho"],"5/8")
        self.assertEqual(sharp["certified_direct_rho_via_separator"],"5/8")
        self.assertEqual(sharp["candidate_direct_variance_floor"],"39/64")
        self.assertEqual(collider["actual_rho"],"0")
        self.assertEqual(collider["certified_direct_rho_via_separator"],"1")
        self.assertEqual(collider["candidate_direct_variance_floor"],"0")
        self.assertFalse(avg["fibers"][0]["within_separator_uniform_verified"])
        self.assertIn("witness",avg["fibers"][0]["within_separator_first_failure"])
        self.assertTrue(avg["fibers"][0]["within_separator_averaged"]["psd"])
        self.assertEqual(avg["certified_direct_rho_via_separator"],"1/2")
        self.assertEqual(avg["actual_rho"],"1/4")

    def test_transmitted_rectangular_manifest_and_common_w_marginal(self):
        from tempfile import TemporaryDirectory
        d=dict(kind="exact-transmitted-joint-law",atoms=[
            [0,0,0,10,"1/12"],[0,0,0,12,"1/12"],
            [1,0,1,11,"1/6"],[1,0,1,12,"1/6"],
            [2,1,4,3,"1/8"],[2,1,4,4,"1/8"],
            [3,1,5,3,"1/8"],[3,1,5,4,"1/8"]],
            within_separator_rho="0",transmitted_rho="3/4")
        with TemporaryDirectory() as temp:
            path=Path(temp)/"transmitted.json"
            path.write_text(json.dumps(d))
            o=json.loads(subprocess.check_output(
                [sys.executable,"infinite_cube.py","block-screen",str(path)],
                cwd=Path(__file__).parent,text=True))
        self.assertEqual(o["certified_direct_rho_via_separator"],"3/4")
        self.assertEqual(o["fibers"][0]["transmitted_J"],
                         [["1/6","0","1/6"],["0","1/3","1/3"]])
        self.assertEqual(o["fibers"][1]["transmitted_J"],[["1/4","1/4"],["1/4","1/4"]])
        self.assertEqual([f["mass"] for f in o["fibers"]],["1/2","1/2"])

    def test_transmitted_route_failure_is_not_direct_failure(self):
        from block_screen import transmitted_audit
        from decimal import Decimal
        d=dict(kind="exact-transmitted-joint-law",
               atoms=[[x,0,x^y,y,"1/4"] for x in (0,1) for y in (0,1)],
               within_separator_rho="0",transmitted_rho="0")
        o=transmitted_audit(d)
        self.assertIsNone(o["certified_direct_rho_via_separator"])
        self.assertEqual(o["certified_direct_rho_by_exact_check"],"0")
        for bad in ({**d,"within_separator_rho":Decimal("0.5")},
                    {**d,"transmitted_rho":"9/8"},
                    {**d,"atoms":[[0,0,0,0,"1/3"],[0,1,0,0,"1/3"],[1,0,0,0,"1/3"]]},
                    {**d,"atoms":[[0,0,0,0,"1/2"],[1,0,0,0,"1/8"]]}):
            with self.assertRaises(ValueError):
                transmitted_audit(bad)
