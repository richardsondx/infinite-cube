import json
import unittest
from fractions import Fraction

from interface_gram import certify, diagnose


def packet(G, D, G_error=0, D_error=0, **kwargs):
    return {"G": G, "D": D, "G_error": G_error, "D_error": D_error,
            "rigorous": True, "error_provenance": "exact synthetic fixture", **kwargs}


class InterfaceGramTests(unittest.TestCase):
    def test_false_coordinate_pass(self):
        G = [[1, "529/625"], ["529/625", 1]]
        D = [["96/625", 0], [0, "96/625"]]
        result = diagnose(G, D, coarse=1)
        self.assertEqual(result["status"], "measured")
        self.assertAlmostEqual(result["generalized_ratio"], 48 / 577)
        self.assertEqual(certify(packet(G, D, witness=[1, 1]), "1/10")["status"],
                         "certified_fail")
        r = result["coarse_residual"]
        self.assertAlmostEqual(r["coarse_reference_fraction"] + r["residual_reference_fraction"], 1)
        self.assertAlmostEqual(sum(r[k] for k in ("coarse_update_contribution",
                                                  "residual_update_contribution",
                                                  "cross_update_contribution")),
                               result["generalized_ratio"])
        self.assertLess(r["cross_update_contribution"], 0)
        json.dumps(result, allow_nan=False)

    def test_null_cancellation_not_dropped(self):
        G, D = [[1, 0], [0, 0]], [[1, 1], [1, 1]]
        self.assertIsNone(diagnose(G, D)["candidate"])
        r = certify(packet(G, D), "1/10")
        self.assertEqual(r["status"], "certified_fail")
        self.assertGreater(Fraction(r["witness_reference_lower"]), 0)
        self.assertLess(Fraction(r["witness_threshold_upper"]), 0)

    def test_exact_null_can_pass_full_matrix(self):
        G, D = [[1, 0], [0, 0]], [[1, 0], [0, 0]]
        self.assertEqual(certify(packet(G, D), "1/10")["status"], "certified_pass")

    def test_radii_threshold(self):
        args = (([[1]], [["1/8"]]), "1/10")
        self.assertEqual(certify(packet(*args[0], D_error="1/100"), args[1])["status"],
                         "certified_pass")
        self.assertEqual(certify(packet(*args[0], D_error="1/10"), args[1])["status"],
                         "inconclusive")
        self.assertEqual(certify(packet([[1]], [[0]], D_error="1/100"), "1/10")["status"],
                         "certified_fail")

    def test_refuses_empirical(self):
        self.assertEqual(certify({"G": [[1]], "D": [[0]]}, "1/10")["status"],
                         "uncertified")
        self.assertEqual(certify(packet([[1]], [[-1]], D_error="1/100"), "1/10")["status"],
                         "invalid_enclosure")
        with self.assertRaises(ValueError):
            certify(packet([[1]], [[0.125]]), "1/10")


if __name__ == "__main__":
    unittest.main()
