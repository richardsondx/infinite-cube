"""Finite 4D periodic Wilson SU(2)/SU(3) Metropolis controls.

Axes are (Euclidean time, x, y, z). Samples estimate a classical Wilson
path integral. A sweep is an algorithmic update, not physical time. The
dimensionless Euclidean action is not a Hamiltonian energy or a mass gap.
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass, field

import numpy as np


GROUPS = {
    "SU2": {"n": 2, "lie_dimension": 3, "rank": 1, "center_order": 2},
    "SU3": {"n": 3, "lie_dimension": 8, "rank": 2, "center_order": 3},
}


def dagger(a: np.ndarray) -> np.ndarray:
    return a.conj().swapaxes(-1, -2)


def haar_su(rng: np.random.Generator, count: int, n: int) -> np.ndarray:
    """Haar SU(n), using complex Gaussian QR then correcting determinant."""
    z = rng.normal(size=(count, n, n)) + 1j * rng.normal(size=(count, n, n))
    q, r = np.linalg.qr(z)
    d = np.diagonal(r, axis1=-2, axis2=-1)
    phases = np.divide(d, np.abs(d), out=np.ones_like(d), where=np.abs(d) > 0)
    q *= phases[:, None, :]
    q[..., :, -1] *= np.linalg.det(q).conj()[:, None]
    return q


def proposal(rng: np.random.Generator, count: int, n: int, step: float) -> np.ndarray:
    """Inverse-symmetric isotropic SU(2) factors, embedded randomly for SU(3)."""
    axis = rng.normal(size=(count, 3))
    norm = np.linalg.norm(axis, axis=1)
    bad = norm == 0
    axis[bad] = [1, 0, 0]
    norm[bad] = 1
    angle = rng.uniform(-step, step, size=count)
    c = np.cos(angle)
    x, y, z = (axis * (np.sin(angle) / norm)[:, None]).T
    out = np.broadcast_to(np.eye(n, dtype=complex), (count, n, n)).copy()
    if n == 2:
        i, j = np.zeros(count, dtype=int), np.ones(count, dtype=int)
    else:
        pairs = np.array([(0, 1), (0, 2), (1, 2)])
        i, j = pairs[rng.integers(0, len(pairs), size=count)].T
    k = np.arange(count)
    out[k, i, i], out[k, j, j] = c + 1j * z, c - 1j * z
    out[k, i, j], out[k, j, i] = y + 1j * x, -y + 1j * x
    return out


def moved(field: np.ndarray, axis: int, offset: int = 1) -> np.ndarray:
    """Return x -> field(x+offset*axis), periodized."""
    return np.roll(field, -offset, axis=axis)


@dataclass
class Wilson4D:
    group: str = "SU2"
    shape: tuple[int, int, int, int] = (4, 4, 4, 4)
    beta: float = 2.0
    seed: int = 0
    step: float = 0.35
    hot: bool = False
    beta_temporal: float | None = None
    beta_spatial: float | None = None
    n: int = field(init=False)
    links: np.ndarray = field(init=False, repr=False)
    rng: np.random.Generator = field(init=False, repr=False)
    volume: int = field(init=False)
    _parities: tuple[np.ndarray, np.ndarray] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.group = self.group.upper().replace("(", "").replace(")", "")
        if self.group not in GROUPS:
            raise ValueError("group must be SU2 or SU3")
        self.n = GROUPS[self.group]["n"]
        self.shape = tuple(self.shape)
        if len(self.shape) != 4 or any(
            isinstance(l, bool) or not isinstance(l, (int, np.integer)) or l < 2 or l % 2
            for l in self.shape
        ):
            raise ValueError("shape must have four even integer extents of at least 2")
        self.volume = math.prod(self.shape)
        if self.volume > 65536:
            raise ValueError("finite control is bounded to 65536 sites")
        if not math.isfinite(self.beta) or self.beta < 0:
            raise ValueError("beta must be finite and nonnegative")
        if (self.beta_temporal is None) != (self.beta_spatial is None):
            raise ValueError("beta_temporal and beta_spatial must both be supplied")
        if self.beta_temporal is None:
            self.beta_temporal = self.beta_spatial = self.beta
        if any(not math.isfinite(b) or b < 0 for b in (self.beta_temporal, self.beta_spatial)):
            raise ValueError("directional beta values must be finite and nonnegative")
        if self.beta_temporal == self.beta_spatial:
            self.beta = self.beta_temporal
        if not math.isfinite(self.step) or not 0 < self.step <= math.pi:
            raise ValueError("step must lie in (0, pi]")
        self.rng = np.random.default_rng(self.seed)
        if self.hot:
            self.links = haar_su(self.rng, 4 * self.volume, self.n).reshape(
                *self.shape, 4, self.n, self.n
            )
        else:
            self.links = np.broadcast_to(
                np.eye(self.n, dtype=complex), (*self.shape, 4, self.n, self.n)
            ).copy()
        parity = np.indices(self.shape, sparse=True)
        even = sum(parity) % 2 == 0
        self._parities = (even, ~even)

    @property
    def isotropic(self) -> bool:
        return self.beta_temporal == self.beta_spatial

    def coupling_metadata(self) -> dict:
        return {
            "beta": self.beta_temporal if self.isotropic else None,
            "beta_temporal": self.beta_temporal,
            "beta_spatial": self.beta_spatial,
            "coupling_mode": "isotropic" if self.isotropic else "anisotropic",
        }

    def staple(self, mu: int, *, weighted: bool = False) -> np.ndarray:
        """Path sum x+mu to x, with optional plane couplings included."""
        u = self.links[..., mu, :, :]
        total = np.zeros_like(u)
        for nu in range(4):
            if nu == mu:
                continue
            v = self.links[..., nu, :, :]
            vm = moved(v, nu, -1)
            forward = moved(v, mu) @ dagger(moved(u, nu)) @ dagger(v)
            backward = dagger(moved(vm, mu)) @ dagger(moved(u, nu, -1)) @ vm
            if weighted:
                beta = self.beta_temporal if 0 in (mu, nu) else self.beta_spatial
                total += beta * forward
                total += beta * backward
            else:
                total += forward
                total += backward
        return total

    def plaquette(self, mu: int, nu: int) -> np.ndarray:
        if not 0 <= mu < nu < 4:
            raise ValueError("plane must satisfy 0 <= mu < nu < 4")
        u, v = self.links[..., mu, :, :], self.links[..., nu, :, :]
        return u @ moved(v, mu) @ dagger(moved(u, nu)) @ dagger(v)

    def measurements(self) -> dict[str, float]:
        """Gauge-invariant mean plaquettes, action, and action per plaquette."""
        spatial = temporal = 0.0
        for mu in range(4):
            for nu in range(mu + 1, 4):
                p = np.trace(self.plaquette(mu, nu), axis1=-2, axis2=-1).real.mean() / self.n
                if mu == 0:
                    temporal += float(p) / 3
                else:
                    spatial += float(p) / 3
        mean = (spatial + temporal) / 2
        temporal_action = 3 * self.volume * self.beta_temporal * (1 - temporal)
        spatial_action = 3 * self.volume * self.beta_spatial * (1 - spatial)
        # Preserve the legacy arithmetic when both directional couplings agree.
        action = 6 * self.volume * self.beta * (1 - mean) if self.isotropic else temporal_action + spatial_action
        action_density = self.beta * (1 - mean) if self.isotropic else action / (6 * self.volume)
        return {
            "mean_plaquette_retr_over_n": mean,
            "spatial_plaquette_retr_over_n": spatial,
            "time_space_plaquette_retr_over_n": temporal,
            "euclidean_wilson_action": action,
            "action_per_plaquette": action_density,
            "euclidean_temporal_plaquette_action": temporal_action,
            "euclidean_spatial_plaquette_action": spatial_action,
        }

    def sweep(self) -> float:
        """One systematic scan of independently updateable direction/parity sets."""
        accepted = 0
        for mu in range(4):
            links = self.links[..., mu, :, :]
            for mask in self._parities:
                s = self.staple(mu, weighted=not self.isotropic)[mask]
                rate = self.beta / self.n if self.isotropic else 1 / self.n
                old = links[mask]
                new = proposal(self.rng, len(old), self.n, self.step) @ old
                delta_log_weight = rate * np.einsum(
                    "nij,nji->n", new - old, s
                ).real
                log_u = np.log1p(-self.rng.random(len(old)))
                take = log_u <= np.minimum(delta_log_weight, 0)
                old[take] = new[take]
                links[mask] = old
                accepted += int(take.sum())
        return accepted / (4 * self.volume)

    def transformed(self, gauges: np.ndarray) -> np.ndarray:
        """x,mu -> g(x) U(x,mu) g(x+mu)^†; caller may set links to result."""
        if gauges.shape != (*self.shape, self.n, self.n):
            raise ValueError("incorrect gauge field shape")
        out = np.empty_like(self.links)
        for mu in range(4):
            out[..., mu, :, :] = gauges @ self.links[..., mu, :, :] @ dagger(moved(gauges, mu))
        return out

    def temporal_trace_covariance(self) -> list[float]:
        """One-configuration, sample-centered wall diagnostic; not a vacuum correlator."""
        wall = np.zeros(self.shape[0])
        for mu in range(1, 4):
            for nu in range(mu + 1, 4):
                local = np.trace(self.plaquette(mu, nu), axis1=-2, axis2=-1).real / self.n
                wall += local.mean(axis=(1, 2, 3)) / 3
        wall -= wall.mean()
        return [float(np.mean(wall * np.roll(wall, lag))) for lag in range(self.shape[0] // 2 + 1)]


def cli(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", default="SU2", type=str)
    parser.add_argument("--shape", nargs=4, type=int, default=(4, 4, 4, 4),
                        metavar=("T", "X", "Y", "Z"))
    parser.add_argument("--beta", type=float, default=2.0, help="isotropic beta, unless both directional betas are supplied")
    parser.add_argument("--beta-temporal", type=float, help="time-space plaquette beta; requires --beta-spatial")
    parser.add_argument("--beta-spatial", type=float, help="space-space plaquette beta; requires --beta-temporal")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--step", type=float, default=0.35)
    parser.add_argument("--hot", action="store_true")
    parser.add_argument("--sweeps", type=int, default=12)
    parser.add_argument("--burn", type=int, default=4)
    args = parser.parse_args(argv)
    if not 0 <= args.burn < args.sweeps <= 10000:
        parser.error("require 0 <= burn < sweeps <= 10000")
    try:
        lattice = Wilson4D(
            args.group, tuple(args.shape), args.beta, args.seed, args.step, args.hot,
            beta_temporal=args.beta_temporal, beta_spatial=args.beta_spatial,
        )
    except ValueError as exc:
        parser.error(str(exc))
    if lattice.volume * args.sweeps > 5_000_000:
        parser.error("requested sweep × volume exceeds pilot work cap 5000000")
    records = []
    acceptance = []
    walls = []
    for i in range(args.sweeps):
        fraction = lattice.sweep()
        if i >= args.burn:
            records.append(lattice.measurements())
            acceptance.append(fraction)
            walls.append(lattice.temporal_trace_covariance())
    payload = {
        "model": "finite periodic 4D Euclidean Wilson lattice (3 space + 1 time)",
        "group": lattice.group,
        "group_properties": GROUPS[lattice.group],
        "axes": ["euclidean_time", "x", "y", "z"],
        "shape": lattice.shape,
        **lattice.coupling_metadata(),
        "seed": lattice.seed,
        "proposal_step_radians": lattice.step,
        "start": "haar_hot" if lattice.hot else "identity_cold",
        "algorithm_sweeps": args.sweeps,
        "burn_sweeps": args.burn,
        "recorded_correlated_samples": len(records),
        "mean_acceptance": float(np.mean(acceptance)),
        "averages": {key: float(np.mean([r[key] for r in records])) for key in records[0]},
        "sample_centered_wall_diagnostic_by_euclidean_lag": np.mean(walls, axis=0).tolist(),
        "physical_quantum_energy": None,
        "physical_mass_gap": None,
        "limits": [
            "No equilibration, effective sample size, or continuum claims from this run.",
            "Wilson action is not quantum energy; Markov sweeps are not Euclidean time.",
            "Finite thermal lags use periodic time; sample-centering does not select a vacuum.",
        ],
    }
    print(json.dumps(payload, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
