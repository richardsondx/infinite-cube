"""Exact invariants of the finite Wilson control; not a continuum test."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

import numpy as np
from wilson4d import GROUPS, Wilson4D, dagger, haar_su, moved, proposal


class Wilson4DTests(unittest.TestCase):
    def check_group(self, m, n):
        e = np.broadcast_to(np.eye(n), m.shape)
        np.testing.assert_allclose(dagger(m) @ m, e, atol=1e-12, rtol=0)
        np.testing.assert_allclose(np.linalg.det(m), 1, atol=1e-12, rtol=0)

    def test_su_generators_and_sweeps(self):
        rng = np.random.default_rng(13)
        for g, props in GROUPS.items():
            n = props["n"]
            with self.subTest(group=g):
                self.check_group(haar_su(rng, 50, n), n)
                self.check_group(proposal(rng, 50, n, 0.75), n)
                lattice = Wilson4D(g, (2, 2, 4, 2), beta=2.5, seed=31, hot=True)
                for _ in range(6):
                    acceptance = lattice.sweep()
                    self.assertGreaterEqual(acceptance, 0)
                    self.assertLessEqual(acceptance, 1)
                self.check_group(lattice.links, n)

    def test_identity_action_and_full_acceptance_at_beta_zero(self):
        for g in GROUPS:
            lattice = Wilson4D(g, (2, 2, 2, 2), beta=0, seed=32)
            self.assertEqual(lattice.measurements()["mean_plaquette_retr_over_n"], 1)
            self.assertEqual(lattice.measurements()["euclidean_wilson_action"], 0)
            self.assertEqual(lattice.sweep(), 1)
            self.assertGreater(np.max(abs(lattice.links - np.eye(lattice.n))), 0.01)

    def test_local_forward_and_backward_staples_against_full_action(self):
        rng = np.random.default_rng(30)
        for group in GROUPS:
            lattice = Wilson4D(group, (2, 2, 4, 4), beta=2.5, seed=42, hot=True)
            for mu in range(4):
                for x in ((0, 0, 0, 0), (1, 1, 3, 3)):
                    idx = x + (mu,)
                    before = lattice.measurements()["euclidean_wilson_action"]
                    old = lattice.links[idx].copy()
                    new = proposal(rng, 1, lattice.n, 1.2)[0] @ old
                    predicted = -(lattice.beta / lattice.n) * np.trace(
                        (new - old) @ lattice.staple(mu)[x]
                    ).real
                    lattice.links[idx] = new
                    after = lattice.measurements()["euclidean_wilson_action"]
                    self.assertAlmostEqual(after - before, predicted, places=10)

    def test_checkerboard_update_action_is_sum_of_local_actions(self):
        rng = np.random.default_rng(57)
        for group in GROUPS:
            lattice = Wilson4D(group, (2, 4, 2, 4), beta=1.5, seed=43, hot=True)
            for mu in range(4):
                for mask in lattice._parities:
                    field = lattice.links[..., mu, :, :]
                    old = field[mask].copy()
                    new = proposal(rng, len(old), lattice.n, 1.0) @ old
                    s = lattice.staple(mu)[mask]
                    before = lattice.measurements()["euclidean_wilson_action"]
                    delta = -(lattice.beta / lattice.n) * np.einsum(
                        "nij,nji->n", new - old, s
                    ).real.sum()
                    field[mask] = new
                    after = lattice.measurements()["euclidean_wilson_action"]
                    self.assertAlmostEqual(after - before, delta, places=10)

    def test_gauge_covariance_of_links_staples_and_plaquettes(self):
        rng = np.random.default_rng(333)
        for group in GROUPS:
            lattice = Wilson4D(group, (2, 2, 2, 4), beta=2.25, seed=11, hot=True)
            n = lattice.n
            gauges = haar_su(rng, lattice.volume, n).reshape(*lattice.shape, n, n)
            p = lattice.plaquette(0, 2)
            staples = [lattice.staple(mu) for mu in range(4)]
            m = lattice.measurements()
            wall = lattice.temporal_trace_covariance()
            lattice.links = lattice.transformed(gauges)
            np.testing.assert_allclose(lattice.plaquette(0, 2), gauges @ p @ dagger(gauges), atol=1e-12)
            for mu, s in enumerate(staples):
                np.testing.assert_allclose(
                    lattice.staple(mu), moved(gauges, mu) @ s @ dagger(gauges), atol=1e-12
                )
            for k, v in lattice.measurements().items():
                self.assertAlmostEqual(m[k], v, places=10)
            np.testing.assert_allclose(wall, lattice.temporal_trace_covariance(), atol=1e-12)

    def test_reproducibility_and_shape_guard(self):
        for group in GROUPS:
            cfg = (group, (2, 2, 2, 2), 1.5, 90, 0.55, True)
            a, b = Wilson4D(*cfg), Wilson4D(*cfg)
            for _ in range(3):
                self.assertEqual(a.sweep(), b.sweep())
                np.testing.assert_array_equal(a.links, b.links)
        with self.assertRaisesRegex(ValueError, "four even"):
            Wilson4D(shape=(2, 2, 3, 2))
        with self.assertRaisesRegex(ValueError, "65536"):
            Wilson4D(shape=(48, 48, 48, 48))

    def test_anisotropic_weighted_staples_match_full_action(self):
        rng = np.random.default_rng(790)
        for group in GROUPS:
            for bt, bs in ((2.7, 0.4), (0, 1.25), (1.25, 0)):
                lattice = Wilson4D(group, (2, 2, 4, 2), seed=417, hot=True,
                                   beta_temporal=bt, beta_spatial=bs)
                for mu in range(4):
                    for x in ((0, 0, 0, 0), (1, 1, 3, 1)):
                        with self.subTest(group=group, bt=bt, bs=bs, mu=mu, site=x):
                            before = lattice.measurements()
                            self.assertAlmostEqual(
                                before["euclidean_wilson_action"],
                                before["euclidean_temporal_plaquette_action"]
                                + before["euclidean_spatial_plaquette_action"],
                                places=12,
                            )
                            idx = x + (mu,)
                            old = lattice.links[idx].copy()
                            new = proposal(rng, 1, lattice.n, 0.9)[0] @ old
                            predicted = -np.trace((new - old) @ lattice.staple(mu, weighted=True)[x]).real / lattice.n
                            lattice.links[idx] = new
                            delta = lattice.measurements()["euclidean_wilson_action"] - before["euclidean_wilson_action"]
                            self.assertAlmostEqual(delta, predicted, places=11)

    def test_matched_directional_params_reproduce_legacy_and_guards(self):
        for group in GROUPS:
            for beta in (0.0, 1.25):
                args = (group, (2, 2, 2, 2), beta, 34, 0.51, True)
                legacy = Wilson4D(*args)
                matched = Wilson4D(*args, beta_temporal=beta, beta_spatial=beta)
                for _ in range(3):
                    self.assertEqual(legacy.sweep(), matched.sweep())
                    np.testing.assert_array_equal(legacy.links, matched.links)
                self.assertEqual(legacy.measurements(), matched.measurements())
                self.assertEqual(legacy.coupling_metadata(), matched.coupling_metadata())
        zeros = Wilson4D(beta_temporal=0, beta_spatial=0, shape=(2, 2, 2, 2), hot=True)
        self.assertEqual(zeros.sweep(), 1.0)
        self.assertEqual(zeros.measurements()["euclidean_wilson_action"], 0.0)
        with self.assertRaisesRegex(ValueError, "must both be supplied"):
            Wilson4D(beta_spatial=0.2)
        with self.assertRaisesRegex(ValueError, "finite and nonnegative"):
            Wilson4D(beta_temporal=2, beta_spatial=-1)

    def test_cli_reports_finite_action_not_quantum_gap(self):
        script = Path(__file__).with_name("wilson4d.py")
        out = subprocess.check_output([
            sys.executable, str(script), "--group", "SU(3)", "--shape", "2", "2", "2", "2",
            "--sweeps", "3", "--burn", "1", "--hot", "--beta-temporal", "4", "--beta-spatial", ".1"
        ], text=True)
        payload = json.loads(out)
        self.assertEqual(payload["group_properties"]["lie_dimension"], 8)
        self.assertEqual(payload["beta_temporal"], 4.0)
        self.assertEqual(payload["beta_spatial"], .1)
        self.assertEqual(payload["coupling_mode"], "anisotropic")
        self.assertIsNone(payload["beta"])
        self.assertEqual(payload["recorded_correlated_samples"], 2)
        self.assertIsNone(payload["physical_quantum_energy"])
        self.assertIsNone(payload["physical_mass_gap"])
        self.assertNotEqual(payload["averages"]["euclidean_wilson_action"], 0)
        self.assertEqual(len(payload["sample_centered_wall_diagnostic_by_euclidean_lag"]), 2)


if __name__ == "__main__":
    unittest.main()
