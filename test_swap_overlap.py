from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
import unittest

from swap_overlap import grade


def tables(p, q):
    return {"kind": "exact-swap-tables", "p": p, "q": q}


class SwapTests(unittest.TestCase):
    def test_all_small_triples_against_pair_sum(self):
        rows = [r for r in product(range(3), repeat=3) if sum(r)]
        for p, q in product(rows, repeat=2):
            values = grade(tables([list(p)], [list(q)]))
            joint = values["joint"]
            pairs = [(a*d, b*c) for a,b in zip(p,q) for c,d in zip(p,q)]
            total = sum(p)*sum(q)
            direct = F(sum(min(a,b) for a,b in pairs), total)
            self.assertEqual(F(joint["swap_acceptance"]), direct)
            self.assertEqual(F(joint["strict_increase"]), F(sum(a for a,b in pairs if a<b), total))
            self.assertEqual(F(joint["tie"]), F(sum(a for a,b in pairs if a==b), total))
            h = F(joint["overlap"])
            self.assertLessEqual(h*h, direct)
            self.assertLessEqual(direct, h)
            self.assertEqual(values["marginal"]["swap_acceptance"], "1")

    def test_separate_normalizations_and_fractional_input(self):
        out = grade(tables([["1/3"],["2/3"]], [[2],[4]]))
        self.assertEqual(out["marginal"], out["joint"])
        self.assertEqual(out["joint"]["tie"], "1")

    def test_refusals(self):
        for bad in ([], [[]], [[1],[1,2]], [[0]], [[True]], [[-1]], [[1.0]],
                    [["1/0"]], [["NaN"]], [[1,2]]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                grade(tables(bad, [[1]]))
        with self.assertRaises(ValueError):
            grade({"kind": "samples", "p": [[1]], "q": [[1]]})

    def test_cli(self):
        root = Path(__file__).resolve().parent
        report = json.loads(subprocess.check_output(
            [sys.executable, "infinite_cube.py", "swap-overlap", "examples/swap-overlap.json"],
            cwd=root))
        self.assertEqual(report["joint"]["swap_acceptance"], "1/2")
        self.assertEqual(report["marginal"]["swap_acceptance"], "1")
