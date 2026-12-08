from fractions import Fraction as F
import unittest

from paired_future import electric_benchmark, grade, KIND


def manifest(g, d, errors=None):
    data = {"kind": KIND, "G": g, "D": d}
    if errors is not None:
        data["entry_errors"] = errors
    return data


class PairedFutureTests(unittest.TestCase):
    def test_positive_robust(self):
        data = manifest([[1, 0], [0, 1]], [["3/4", "1/16"], ["1/16", "3/4"]],
                        {"G": [[0, 0], [0, 0]], "D": [["1/32", "1/32"], ["1/32", "1/32"]]})
        self.assertEqual(grade(data, "1/2")["status"], "certified_comparison")

    def test_combination_fails_despite_passing_diagonals(self):
        data = manifest([[1, 0], [0, 1]], [["3/4", "1/2"], ["1/2", "3/4"]])
        result = grade(data, "1/2")
        self.assertEqual(result["status"], "certified_negative_witness")
        self.assertLess(F(result["worst_case_witness_quadratic_form"]), 0)

    def test_inconclusive(self):
        self.assertEqual(grade(manifest([[1]], [["1/2"]],
                         {"G": [[0]], "D": [["1/4"]]}), "1/2")["status"], "inconclusive")

    def test_wilson_scalar_enclosure_and_provenance(self):
        beta = F(9, 4)
        low = F(3, 4) * F(1, 2**24) / (1 + 6 * beta) ** 2
        center, error = (F(1, 4) + low) / 2, (F(1, 4) - low) / 2
        data = manifest([[str(center)]], [[str(center)]],
                        {"G": [[str(error)]], "D": [[str(error)]]})
        data["provenance"] = "private-hinge proof, pinned Wilson law"
        result = grade(data, str(2 * low))
        self.assertEqual(result["status"], "certified_comparison")
        self.assertEqual(result["provenance"], data["provenance"])

    def test_unsupported_floats_and_asymmetric_errors(self):
        with self.assertRaises(ValueError):
            grade(manifest([[1]], [[0.5]]), "1/2")
        with self.assertRaises(ValueError):
            grade(manifest([[1, 0], [0, 1]], [[1, 0], [0, 1]],
                  {"G": [[0, 0], [0, 0]], "D": [[0, 0], [1, 0]]}), "1/2")

    def test_electric_exact_interval(self):
        result = electric_benchmark(8, 8, "1/2", edges=8)
        low, high = map(F, result["exact_rational_D_interval"])
        self.assertTrue(F(1, 32) < low <= high <= F(1, 16))
        self.assertEqual(result["status"], "certified_comparison")
        self.assertEqual(result["loop_edges"], 8)


if __name__ == "__main__":
    unittest.main()
