"""Finite-observable regression checks, not continuum or equilibrium claims."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

import numpy as np

from wilson4d import Wilson4D, haar_su
from wilson_study import (
    connected_estimate, estimates, lattice_lag, moments, plaquette_field,
    run_study, spatial_kernel,
)


class WilsonStudyTests(unittest.TestCase):
    def test_periodic_time_all_origins_and_correct_marks(self):
        obs = np.arange(8., dtype=float)[:, None, None, None] * np.ones((1, 2, 2, 2))
        out = moments(obs, 2, 1)
        self.assertEqual(out[0], 3.5)
        self.assertEqual(out[1], 17.5)
        self.assertEqual(out[2], sum(t * ((t + 2) % 8) for t in range(8)) / 8)
        self.assertEqual(out[2], out[3])
        self.assertEqual(out[4], sum(t * ((t + 4) % 8) for t in range(8)) / 8)

    def test_independent_chain_subtraction_and_paired_contrast(self):
        raw = np.array([[1, 6, 5, 4, 3], [2, 7, 6, 5, 4], [3, 8, 7, 6, 5]], dtype=float)
        cross = (1*2 + 1*3 + 2*3) / 3
        expected = [7-cross, 6-cross, 5-cross, 4-cross, 1, 2, 1]
        np.testing.assert_allclose(connected_estimate(raw), expected, atol=0, rtol=0)
        self.assertEqual(estimates(raw)["retained_signal_drop"]["independent_chain_jackknife_se"], 0)
        self.assertIsNone(estimates(raw[:2])["connected_at_zero"]["independent_chain_jackknife_se"])

    def test_rounding_and_guard(self):
        self.assertEqual(lattice_lag(.625, .25, 8), 3)
        self.assertEqual(lattice_lag(.5, .25, 8, True), 2)
        with self.assertRaisesRegex(ValueError, "integer multiple"):
            lattice_lag(.61, .25, 8, True)
        with self.assertRaisesRegex(ValueError, "usable positive"):
            lattice_lag(.01, .25, 8)
        with self.assertRaisesRegex(ValueError, "half the periodic"):
            lattice_lag(1.1, .25, 8)
        with self.assertRaisesRegex(ValueError, r"2\*prefilter"):
            run_study(shape=(8, 2, 2, 2), tau=.58, prefilter=.34)

    def test_heat_kernel_and_local_gauge_invariance(self):
        lattice = Wilson4D("SU3", (2, 2, 4, 2), seed=123, hot=True)
        filt = spatial_kernel(lattice.shape[1:], .25, .375)
        self.assertEqual(filt[0, 0, 0], 1)
        self.assertTrue(np.all((filt > 0) & (filt <= 1)))
        raw = plaquette_field(lattice)
        obs = plaquette_field(lattice, filt)
        np.testing.assert_allclose(raw.mean(axis=(1, 2, 3)), obs.mean(axis=(1, 2, 3)), atol=1e-14)
        self.assertLess(float(obs.std()), float(raw.std()))
        g = haar_su(np.random.default_rng(99), lattice.volume, 3).reshape(*lattice.shape, 3, 3)
        lattice.links = lattice.transformed(g)
        np.testing.assert_allclose(obs, plaquette_field(lattice, filt), atol=1e-13, rtol=0)

    def test_actual_chains_both_groups_and_reported_physical_grid(self):
        for group in ("SU2", "SU3"):
            with self.subTest(group=group):
                settings = dict(group=group, shape=(8, 2, 2, 2), spacing=.25,
                                tau=.48, prefilter=.25, sigma=.125,
                                chains=4, sweeps=5, burn=2, thin=2)
                a = run_study(**settings)
                self.assertEqual(a, run_study(**settings))
                self.assertEqual(a["physical_extents_in_axis_order"], (2., .5, .5, .5))
                self.assertEqual(a["tau_used_physical"], .5)
                self.assertEqual(a["prefilter_marks"]["reference_sites"], 2)
                self.assertEqual(a["prefilter_marks"]["test_sites"], 4)
                means = a["observables"]
                c0 = means["connected_at_zero"]["estimate"]
                c2 = means["connected_at_prefilter_reference"]["estimate"]
                c4 = means["connected_at_prefilter_test"]["estimate"]
                diagnostics = a["connected_transfer_diagnostics"]
                self.assertEqual(diagnostics["moment_ratio_lag_sites"], 2)
                self.assertAlmostEqual(diagnostics["moment_ratios"]["d"], (c0 - c2) / c0)
                self.assertAlmostEqual(diagnostics["moment_ratios"]["e"], (c0 - 2*c2 + c4) / c0)
                self.assertEqual(a["by_start_type"]["hot"]["independent_chains"], 2)
                self.assertEqual(a["chain_records"][0]["recorded_correlated_sweeps"], 2)
                self.assertEqual(len({r["chain_seed"] for r in a["chain_records"]}), 4)
                self.assertIsNone(a["physical_quantum_energy"])
                self.assertIsNone(a["physical_mass_gap"])
                self.assertIsNotNone(a["observables"]["connected_at_zero"]["independent_chain_jackknife_se"])
                json.dumps(a, allow_nan=False)

    def test_directional_cli_flags_and_report(self):
        script = Path(__file__).with_name("wilson_study.py")
        out = subprocess.check_output([
            sys.executable, str(script), "--shape", "8", "2", "2", "2",
            "--chains", "4", "--sweeps", "4", "--burn", "1", "--a", ".25", "--tau", ".5",
            "--beta-temporal", "4", "--beta-spatial", ".0625",
        ], text=True)
        output = json.loads(out)
        self.assertEqual(output["beta_temporal"], 4.0)
        self.assertEqual(output["beta_spatial"], .0625)
        self.assertEqual(output["coupling_mode"], "anisotropic")
        self.assertIsNone(output["beta"])
        self.assertIsNone(output["physical_mass_gap"])
        with self.assertRaisesRegex(ValueError, "must both be supplied"):
            run_study(shape=(8,2,2,2), sweeps=4, burn=2, beta_temporal=8)

    def test_standalone_cli(self):
        out = subprocess.check_output([
            sys.executable, str(Path(__file__).with_name("wilson_study.py")),
            "--group", "SU3", "--shape", "8", "2", "2", "2", "--chains", "4",
            "--sweeps", "4", "--burn", "1", "--a", ".25", "--tau", ".5",
            "--prefilter", ".25", "--strict-lags",
        ], text=True)
        self.assertEqual(json.loads(out)["prefilter_marks"]["test_sites"], 4)


if __name__ == "__main__":
    unittest.main()
