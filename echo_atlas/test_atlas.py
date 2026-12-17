import unittest
from fractions import Fraction as F
from echo_atlas.atlas import example, measure


class EchoTests(unittest.TestCase):
    def test_same_signal_different_locations(self):
        for memory, tagged in [(F(0), 0.25), (F(1), 1)]:
            result = measure(example(y=memory))
            band = [m for m in result["modes"] if m[0] >= 0.9]
            self.assertAlmostEqual(sum(w for _, w, _ in band), 1)
            self.assertAlmostEqual(sum(d for _, _, d in band), tagged)
            self.assertAlmostEqual(sum(result["cross_by_mode"]), 0)
            self.assertEqual(result["guess_exact"], str(F(tagged)))

    def test_cancellation(self):
        data = example(1)
        data["labels"] = ["minus", "plus"]
        self.assertAlmostEqual(measure(data)["cross_by_mode"][-1], -0.5)

    def test_bad_transfers(self):
        for matrix in ([[0, 1], [1, 0]], [[1, 0], [1, 0]], [[1, 1], [1, 1]]):
            with self.assertRaises(ValueError):
                measure(dict(example(1), P=matrix))

    def test_constant(self):
        with self.assertRaises(ValueError):
            measure(dict(example(1), signal=[1, 1]))
