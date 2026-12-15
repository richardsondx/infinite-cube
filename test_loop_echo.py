import json
import random
import unittest
from fractions import Fraction as Q
from pathlib import Path
from loop_echo import trace


class LoopEchoTests(unittest.TestCase):
    def test_opposing_reveals(self):
        data = json.loads(Path(__file__).with_name("loop_echo").joinpath("demo.json").read_text())
        for sign in (1, -1):
            report = trace(data["rows"], data["order"][::sign])
            self.assertEqual([r["delta"] for r in report], [0, Q(sign, 2), Q(-sign, 2)])
            self.assertTrue(all(r["total"] == 0 for r in report))

    def test_direct_replica_oracle(self):
        rng = random.Random(321)
        for _ in range(100):
            rows = [(rng.randrange(1, 6), rng.randint(-4, 4), rng.randint(-3, 3),
                     {key: rng.randrange(2) for key in "abc"}) for _ in range(9)]
            mass = sum(row[0] for row in rows)
            for i, record in enumerate(trace(rows, "abc")):
                residual = Q()
                for w, x, y, obs in rows:
                    matches = [(v, f, g) for v, f, g, o in rows
                               if all(obs[k] == o[k] for k in "abc"[:i])]
                    for v, f, g in matches:
                        residual += Q(w*v*(x-f)*(y-g), 2*mass*sum(t[0] for t in matches))
                self.assertEqual(record["residual"], residual)

    def test_invalid_inputs(self):
        for rows in ([], [(0, 1, 2, {})], [(1.5, 0, 1, {})]):
            with self.assertRaises((TypeError, ValueError)):
                trace(rows, [])
        with self.assertRaises(ValueError):
            trace([(1, 0, 0, {})], ["x", "x"])
        self.assertEqual(trace([("1/2", "3/2", -1, {})], [])[0]["total"], 0)
