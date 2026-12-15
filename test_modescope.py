import math
import unittest
from pathlib import Path
from fractions import Fraction as Q
from modescope import width, physical, moments
from modescope.block import run
from modescope.__main__ import render


class ModeTests(unittest.TestCase):
    def test_block(self):
        for beta in (1, 2):
            x = run(beta=beta)
            y = run(22, beta)
            for (a, b), (c, d) in zip(x['channels_in_billionths'], y['channels_in_billionths']):
                self.assertTrue(a <= c <= d <= b)
        self.assertAlmostEqual(run()['mean'], 0.24090650052)

    def test_width(self):
        self.assertAlmostEqual(width(1, 1), 1 / 841)
        self.assertAlmostEqual(width(2, 1), 1 / 361)
        self.assertGreater(width(128, 128), width(128, 1))

    def test_physical(self):
        for k in [1, 4, 32, 128]:
            for L in [2, 8, 16, 64]:
                for m in [0, 1]:
                    lo, hi = physical(L, k, m)
                    lam = 12*math.sin(math.pi/(2*L*k))**2+(m/k)**2
                    q = math.exp(-4*k*math.asinh(math.sqrt(lam)/2))
                    self.assertLessEqual(lo, q)
                    self.assertLessEqual(q, hi)
        data = moments(16, 4, 0)['prefix'][0]['C']
        self.assertGreater(Q(data[1][0]), Q(1, 2))
        self.assertLess(physical(8, 4, 0)[1], Q(1, 2))

    def test_scope(self):
        with self.assertRaises(ValueError):
            width(0, 1)
        with self.assertRaises(ValueError):
            physical(1, 1, 0)
        with self.assertRaises(ValueError):
            run(beta=3)

    def test_offline(self):
        self.assertEqual(render(), Path(__file__).with_name('modescope').joinpath('index.html').read_text())
