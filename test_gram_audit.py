import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import tempfile
import unittest

from gram_audit import add_arguments, audit_exact, audit_float, masked_near_null_control, run_from_args


class GramAuditTest(unittest.TestCase):
    def test_exact_singular_valid(self):
        out = audit_exact({"G0":[[0,0,0],[0,2,2],[0,2,2]],
                           "Gtau":[[0,0,0],[0,1,1],[0,1,1]]},"1/2")
        self.assertTrue(out["comparison_certified"])
        self.assertEqual(out["checks"]["G0"]["rank"],1)
        self.assertEqual(out["checks"]["qG0_minus_Gtau"]["rank"],0)

    def test_invalid_zero_pivot_cross_and_lift(self):
        out = audit_exact({"G0":[[1,0,0],[0,3,0],[0,0,3]],
                           "Gtau":[[0,0,1],[0,1,1],[1,1,2]]},1)
        # Later form has a zero pivot and a nonzero row (PSD impossible).
        self.assertFalse(out["checks"]["Gtau"]["psd"])
        self.assertLess(F(out["checks"]["Gtau"]["quadratic_form"]),0)
        # Separate example: first Schur complement has a negative pivot.
        out = audit_exact({"G0":[[2,1],[1,2]],"Gtau":[[1,2],[2,2]]},1)
        defect = out["checks"]["qG0_minus_Gtau"]
        self.assertFalse(defect["psd"])
        v = list(map(F,defect["negative_witness"]))
        self.assertEqual(v[0]**2-2*v[0]*v[1],F(defect["quadratic_form"]))

    def test_near_null_control(self):
        out = masked_near_null_control()
        self.assertTrue(all(F(r)<F(out["q"]) for r in out["visible_axis_quotients"]))
        self.assertEqual(F(out["hidden_exact_ratio"]),1)
        self.assertFalse(out["exact"]["comparison_certified"])
        self.assertFalse(out["exact"]["checks"]["qG0_minus_Gtau"]["psd"])
        self.assertEqual(out["float"]["excluded_dimension"],1)
        self.assertAlmostEqual(out["float"]["generalized_max_on_retained"]["eigenvalue"],.25)

    def test_float_kernel_cross_leak_and_witness(self):
        out = audit_float({"G0":[[1,0],[0,0]],"Gtau":[["1/4","1/8"],["1/8","1/4"]]},"1/2")
        self.assertGreater(out["excluded_cross_coupling_relative"],.1)
        self.assertGreater(out["excluded_internal_coupling_relative"],.1)
        self.assertLess(out["checks"]["qG0_minus_Gtau"]["min_direction_quadratic_form_scaled"],0)
        self.assertAlmostEqual(out["generalized_max_on_retained"]["direct_rayleigh_quotient"],.25)

    def test_full_direction_and_scaling(self):
        a={"G0":[[2,1],[1,2]],"Gtau":[[1,"1/2"],["1/2",1]]}
        out=audit_float(a,"3/4")
        self.assertEqual(out["retained_rank"],2)
        self.assertAlmostEqual(out["generalized_max_on_retained"]["direct_rayleigh_quotient"],.5)
        self.assertEqual(out["checks"]["qG0_minus_Gtau"]["negative_eigenvalues_beyond_tolerance"],0)
        self.assertFalse(out["comparison_certified"])

    def test_exact_decimal_cli(self):
        with tempfile.TemporaryDirectory() as work:
            path=Path(work,"gram.json")
            path.write_text('{"G0":[[0.100000000000000000000000001]],"Gtau":[[0.05]]}')
            parser=argparse.ArgumentParser()
            add_arguments(parser)
            out=run_from_args(parser.parse_args([str(path),"--exact","--q","1/2"]))
            self.assertTrue(out["comparison_certified"])
            self.assertEqual(out["checks"]["qG0_minus_Gtau"]["rank"],1)
            json.dumps(out,allow_nan=False)

    def test_invalid_inputs(self):
        for data in ({},{"G0":[[1]],"Gtau":[[1,2],[0,1]]},
                     {"G0":[[1,1],[0,1]],"Gtau":[[0,0],[0,0]]},
                     {"G0":[[1.0]],"Gtau":[[0]]}):
            with self.subTest(data=data), self.assertRaises(ValueError):
                audit_exact(data)

    def test_empty_range_has_no_ratio(self):
        out=audit_float({"G0":[[0]],"Gtau":[[0]]})
        self.assertEqual(out["retained_rank"],0)
        self.assertIsNone(out["generalized_max_on_retained"])
        json.dumps(out,allow_nan=False)


if __name__ == "__main__":
    unittest.main()
