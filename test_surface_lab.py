import unittest
from pathlib import Path
from surface_lab.__main__ import render
from surface_lab.seam import binary
from surface_lab.spectrum import su2
from surface_lab.twins import twins


class SurfaceTests(unittest.TestCase):
    def test_walls(self):
        for mask in range(15):
            self.assertEqual(binary(mask)[0], '0')
        self.assertEqual(binary(15), ['144/4225', '144/4433', '144/5525', '0', '-36/325'])
        with self.assertRaises(ValueError):
            binary(16)

    def test_character_sum(self):
        for b in range(1, 7):
            report = su2(b)
            lo, hi = report['interval']
            self.assertGreater(lo, 0)
            self.assertLessEqual(hi - lo, 2)
            self.assertAlmostEqual(sum(m[3] for m in report['modes']), report['cov'], places=10)
        self.assertEqual(su2(2)['interval'], [3569206966837, 3569206966838])
        with self.assertRaises(ValueError):
            su2(7)

    def test_projections(self):
        self.assertEqual(twins(), 1024)

    def test_viewer(self):
        self.assertEqual(render(), Path(__file__).with_name('surface_lab').joinpath('index.html').read_text())
