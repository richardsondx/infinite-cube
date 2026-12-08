"""Independent-chain finite periodic 4D Wilson covariance pilot.

The probe is the real normalized trace of the three positively oriented
spatial plaquettes based at a site, optionally spatially Gaussian-smoothed.
This is a dimensionless finite-regulator observable, not a renormalized field.
"""
from __future__ import annotations

import argparse
import json
import math

import numpy as np

from wilson4d import GROUPS, Wilson4D


def lattice_lag(tau: float, spacing: float, temporal_extent: int, strict: bool = False) -> int:
    """Nearest integer lag (ties upward); reject wraparound and zero shortcuts."""
    if not math.isfinite(spacing) or spacing <= 0 or not math.isfinite(tau) or tau <= 0:
        raise ValueError("spacing and tau must be finite and positive")
    ratio = tau / spacing
    if not math.isfinite(ratio) or ratio > temporal_extent / 2 + 1e-12:
        raise ValueError("tau must not exceed half the periodic physical time extent")
    lag = math.floor(ratio + 0.5)
    if not 1 <= lag <= temporal_extent // 2:
        raise ValueError("tau rounds outside the usable positive periodic lags")
    if strict and not math.isclose(ratio, lag, rel_tol=0, abs_tol=1e-10):
        raise ValueError("strict lags require tau to be an integer multiple of spacing")
    return lag


def spatial_kernel(shape: tuple[int, int, int], spacing: float, sigma: float) -> np.ndarray | None:
    """Periodic heat-kernel multiplier exp(-sigma²*(-Delta_a)/2)."""
    if not math.isfinite(sigma) or sigma < 0:
        raise ValueError("sigma must be finite and nonnegative")
    if not math.isfinite(spacing) or spacing <= 0:
        raise ValueError("spacing must be finite and positive")
    if sigma == 0:
        return None
    modes = np.ix_(*(np.fft.fftfreq(n) for n in shape))
    # The lattice Fourier symbol is 4/a² * sum sin²(pi*k/N).
    with np.errstate(over="ignore", invalid="ignore"):
        ratio = np.divide(sigma, spacing)
        symbol = sum(np.sin(np.pi * k) ** 2 for k in modes)
        if ratio >= 1e150:
            return (symbol == 0).astype(float)
        return np.exp(-2 * ratio**2 * symbol)


def plaquette_field(lattice: Wilson4D, spatial_filter: np.ndarray | None = None) -> np.ndarray:
    """Gauge-invariant scalar field O(t,x) on every spatial site and time."""
    obs = sum(
        np.trace(lattice.plaquette(mu, nu), axis1=-2, axis2=-1).real
        for mu in range(1, 4) for nu in range(mu + 1, 4)
    ) / (3 * lattice.n)
    if spatial_filter is None:
        return obs
    return np.fft.ifftn(
        np.fft.fftn(obs, axes=(1, 2, 3)) * spatial_filter,
        axes=(1, 2, 3),
    ).real


def moments(obs: np.ndarray, lag: int, prefilter_lag: int = 0) -> np.ndarray:
    """Mean and products with all temporal origins; no per-wall centering."""
    r = 2 * prefilter_lag
    if (obs.ndim != 4 or lag < 1 or prefilter_lag < 0 or r + lag > obs.shape[0] // 2):
        raise ValueError("invalid periodic lag, prefilter and/or four-dimensional observation")
    products = {}
    requested = (0, lag, r, r + lag)
    for sites in dict.fromkeys(requested):
        products[sites] = np.mean(obs * np.roll(obs, -sites, axis=0))
    return np.array([np.mean(obs), *(products[i] for i in requested)], dtype=float)


def connected_estimate(rows: np.ndarray) -> np.ndarray:
    """Connected G(0), G(tau), G(2p), G(2p+tau), and their contrasts.

    Each row holds means from one independent chain. E[mu_i mu_j]=mu²
    for i!=j when the chains have equilibrated to the same target; using
    within-chain squares would bias the subtraction. Raw products and
    single-point means may use the same recorded configurations.
    """
    if rows.ndim != 2 or rows.shape[1] != 5 or len(rows) < 2:
        raise ValueError("need at least two raw independent chain rows")
    m = rows[:, 0]
    n = len(rows)
    subtraction = ((m.sum() ** 2) - np.dot(m, m)) / (n * (n - 1))
    raw = rows[:, 1:].mean(axis=0)
    return np.array([
        *(raw - subtraction), raw[0] - raw[1], raw[0] - raw[2], raw[2] - raw[3],
    ])


def estimates(rows: np.ndarray) -> dict:
    point = connected_estimate(rows)
    n = len(rows)
    se = [None] * len(point)
    if n >= 3:
        reps = np.array([connected_estimate(np.delete(rows, i, axis=0)) for i in range(n)])
        se = np.sqrt((n - 1) / n * np.sum((reps - reps.mean(axis=0)) ** 2, axis=0)).tolist()
    labels = (
        "connected_at_zero", "connected_at_realized_tau",
        "connected_at_prefilter_reference", "connected_at_prefilter_test",
        "connected_zero_minus_tau", "omitted_signal_drop", "retained_signal_drop",
    )
    return {
        label: {"estimate": float(v), "independent_chain_jackknife_se": e}
        for label, v, e in zip(labels, point, se)
    }


def moment_ratios(rows: np.ndarray) -> dict[str, float | None]:
    """Finite estimator diagnostic only; sampling can violate moment positivity."""
    c0, _, c1, c2, *_ = connected_estimate(rows)
    if c0 <= 0:
        return {"d": None, "e": None}
    return {"d": float((c0 - c1) / c0), "e": float((c0 - 2 * c1 + c2) / c0)}


def innovation_report(rows: np.ndarray, spacing: float, tau: float) -> dict:
    """Diagnostic for microscopic lags 0,2a,4a; never returns a certificate."""
    def estimate(x):
        c0,c2,_,c4,*_=connected_estimate(x)
        return np.array([c0,c2,c4,c0-c2,c0-2*c2+c4])
    x=estimate(rows)
    reps=np.array([estimate(np.delete(rows,i,axis=0)) for i in range(len(rows))])
    se=np.sqrt((len(rows)-1)/len(rows)*np.sum((reps-reps.mean(axis=0))**2,axis=0))
    c0,c2,c4,a,b=x
    d,e=(a/c0,b/c0) if c0>0 else (None,None)
    n=math.ceil(tau/(2*spacing))
    admissible=d is not None and 0<d<=1 and d*d<=e<=d
    signal=bool(min(c0-2*se[0],a-2*se[3],b-2*se[4])>0)
    return dict(lag_sites=[0,2,4],lags_physical=[0,2*spacing,4*spacing],n=n,
                formula_physical_time=2*n*spacing,
                metrics={name:dict(estimate=float(m),independent_chain_jackknife_se=float(v))
                         for name,m,v in zip(("C0","C2","C4","C0_minus_C2","C0_minus_2C2_plus_C4"),x,se)},
                d=d,e=e,second_to_first_squared=e/(d*d) if admissible else None,
                status="candidate diagnostic only" if admissible and signal else "ungraded",
                certificate=False,notes="Two-SE signal screen is heuristic; no continuum, thermalization or transfer-measure claim.")

def run_study(
    group: str = "SU2", shape: tuple[int, int, int, int] = (8, 4, 4, 4),
    beta: float = 2.5, spacing: float = 0.25, tau: float = 0.5, sigma: float = 0.0,
    chains: int = 8, sweeps: int = 40, burn: int = 20, thin: int = 2, seed: int = 1729,
    step: float = 0.35, starts: str = "mixed", strict_lags: bool = False, prefilter: float = 0.0,
    beta_temporal: float | None = None, beta_spatial: float | None = None,
    spacing_spatial: float | None = None,
) -> dict:
    """Bounded experiment; emits enough chain summaries to recompute its SE."""
    shape = tuple(shape)
    if len(shape) != 4 or any(
        isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 2 or n % 2
        for n in shape
    ):
        raise ValueError("shape must contain four even integer extents, each at least 2")
    shape = tuple(int(x) for x in shape)
    if not 3 <= chains <= 256 or not 0 <= burn < sweeps <= 10000 or not 1 <= thin <= sweeps:
        raise ValueError("require 3..256 chains, 0 <= burn < sweeps <= 10000, 1 <= thin <= sweeps")
    if starts not in {"hot", "cold", "mixed"}:
        raise ValueError("starts must be hot, cold, or mixed")
    if starts == "mixed" and chains < 4:
        raise ValueError("mixed starts require at least two chains of each kind")
    volume = math.prod(shape)
    if volume > 65536 or volume * chains * sweeps > 20_000_000:
        raise ValueError("study exceeds 65536 sites or bounded work (20000000 site-sweeps)")
    lag = lattice_lag(tau, spacing, shape[0], strict_lags)
    if not math.isfinite(prefilter) or prefilter < 0:
        raise ValueError("prefilter must be finite and nonnegative")
    prefilter_lag = lattice_lag(prefilter, spacing, shape[0], strict_lags) if prefilter else 0
    ref_lag = 2 * prefilter_lag
    if 2 * prefilter + tau > (shape[0] // 2) * spacing + 1e-12 * spacing or ref_lag + lag > shape[0] // 2:
        raise ValueError("require both requested and realized 2*prefilter+tau <= half the physical time extent")
    spatial_spacing = spacing if spacing_spatial is None else spacing_spatial
    if not math.isfinite(spatial_spacing) or spatial_spacing<=0:
        raise ValueError("spacing_spatial must be finite and positive")
    extents = (shape[0]*spacing,*(length*spatial_spacing for length in shape[1:]))
    if not all(math.isfinite(extent) for extent in extents):
        raise ValueError("physical extents must remain finite")
    kernel = spatial_kernel(shape[1:], spatial_spacing, sigma)
    algorithm = np.random.SeedSequence(seed)
    records = []
    for i, child in enumerate(algorithm.spawn(chains)):
        child_seed = int(child.generate_state(1, dtype=np.uint64)[0])
        hot_start = starts == "hot" or (starts == "mixed" and i % 2 == 0)
        lattice = Wilson4D(
            group, shape, beta, child_seed, step, hot_start,
            beta_temporal=beta_temporal, beta_spatial=beta_spatial,
        )
        total = np.zeros(5)
        micro_total = np.zeros(5) if shape[0]>=8 else None
        acceptance_acc = 0.0
        recorded = 0
        for sweep in range(sweeps):
            accept = lattice.sweep()
            if sweep >= burn:
                acceptance_acc += accept
                if (sweep - burn) % thin == 0:
                    obs=plaquette_field(lattice,kernel)
                    total += moments(obs,lag,prefilter_lag)
                    if micro_total is not None:
                        micro_total += moments(obs,2,1)
                    recorded += 1
        raw = (total / recorded).tolist()
        records.append({
            "chain": i, "chain_seed": child_seed, "start": "hot" if hot_start else "cold",
            "recorded_correlated_sweeps": recorded, "mean_acceptance_after_burn": acceptance_acc / (sweeps - burn),
            "moments": raw,
            "moments_at_microscopic_lags": (micro_total/recorded).tolist() if micro_total is not None else None,
        })
    rows = np.asarray([r["moments"] for r in records])
    by_start = {}
    for mode in ("hot", "cold"):
        selected = np.asarray([r["moments"] for r in records if r["start"] == mode])
        if len(selected) >= 2:
            by_start[mode] = {"independent_chains": len(selected), "observables": estimates(selected)}
    summary = estimates(rows)
    return {
        "model": "finite periodic 4D Euclidean Wilson lattice study",
        "group": lattice.group,
        "group_properties": GROUPS[lattice.group],
        "axes": ["euclidean_time", "x", "y", "z"],
        "shape": shape, **lattice.coupling_metadata(), "spacing": spacing,
        "spacing_temporal": spacing, "spacing_spatial": spatial_spacing,
        "physical_extents_in_axis_order": extents, "physical_spatial_extents": extents[1:],
        "physical_temporal_extent": extents[0],
        "sigma_requested_physical": sigma, "sigma_used_physical": sigma,
        "spatial_probe": "mean normalized real spatial plaquette trace at a site; periodic spatial heat smearing at sigma",
        "tau_requested_physical": tau, "tau_used_physical": lag * spacing, "lag_sites": lag,
        "tau_rounding_error_physical": lag * spacing - tau, "strict_lag_alignment": strict_lags,
        "tau_rounding": "nearest lattice lag, ties upward; no wrapping beyond T/2",
        "time_origins_per_configuration": shape[0],
        "prefilter_requested_physical": prefilter, "prefilter_used_physical": prefilter_lag * spacing,
        "prefilter_marks": {
            "reference_sites": ref_lag, "test_sites": ref_lag + lag,
            "reference_physical": ref_lag * spacing, "test_physical": (ref_lag + lag) * spacing,
        },
        "seed": seed, "independent_chains": chains, "algorithm_sweeps_each": sweeps,
        "burn_sweeps_each": burn, "thin_sweeps": thin, "start_policy": starts,
        "step": step, "mean_acceptance_after_burn": float(np.mean([r["mean_acceptance_after_burn"] for r in records])),
        "observables": summary, "by_start_type": by_start,
        "microscopic_innovation": innovation_report(np.asarray([r["moments_at_microscopic_lags"] for r in records]),spacing,tau) if shape[0]>=8 else {"status":"ungraded","reason":"need T>=8 to represent lag four without wrapping"},
        "connected_transfer_diagnostics": {
            "omitted_signal_drop": summary["omitted_signal_drop"],
            "retained_signal_drop": summary["retained_signal_drop"],
            "moment_ratios": moment_ratios(rows) if ref_lag == lag else None,
            "moment_ratio_lag_sites": lag if ref_lag == lag else None,
            "moment_ratios_scope": "Only for equally spaced marks 0,lag,2*lag; no positivity or certification claim",
        },
        "chain_moments_order": [
            "mean_probe", "raw_probe_square", "raw_lag_product",
            "raw_prefilter_reference_product", "raw_prefilter_test_product",
        ],
        "chain_records": records,
        "physical_quantum_energy": None, "physical_mass_gap": None,
        "limits": [
            "Subtracts the finite periodic ensemble mean squared with independent chains, not a selected vacuum.",
            "Uncertainty resamples whole independent chains, not sweeps or translated lattice sites.",
            "Jackknife standard errors are approximate and do not bound equilibration or cutoff error.",
            "Hot/cold differences are diagnostics; equal beta across groups or spacings does not match scales.",
            "The probe is dimensionless and not renormalized; the marked physical spacing is user supplied.",
            "Directional bare beta values do not determine renormalized temporal versus spatial spacing.",
            "Prefilter marks sample shifted correlation lags, not an implemented selected-vacuum operator.",
            "Neither the finite observable nor its shape bounds all states or establishes a continuum gap.",
        ],
    }


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--group", default="SU2")
    parser.add_argument("--shape", nargs=4, type=int, default=(8, 4, 4, 4), metavar=("T", "X", "Y", "Z"))
    parser.add_argument("--beta", type=float, default=2.5, help="isotropic beta, unless both directional betas are supplied")
    parser.add_argument("--beta-temporal", type=float, help="time-space plaquette beta; requires --beta-spatial")
    parser.add_argument("--beta-spatial", type=float, help="space-space plaquette beta; requires --beta-temporal")
    parser.add_argument("--spacing", "--a", "--spacing-temporal", type=float, default=0.25, help="declared temporal lattice spacing")
    parser.add_argument("--spacing-spatial", type=float, help="declared spatial spacing; defaults to temporal spacing")
    parser.add_argument("--tau", type=float, default=0.5)
    parser.add_argument("--sigma", type=float, default=0.0)
    parser.add_argument("--prefilter", type=float, default=0.0)
    parser.add_argument("--chains", type=int, default=8)
    parser.add_argument("--sweeps", type=int, default=40)
    parser.add_argument("--burn", type=int, default=20)
    parser.add_argument("--thin", type=int, default=2)
    parser.add_argument("--seed", type=int, default=1729)
    parser.add_argument("--step", type=float, default=0.35)
    parser.add_argument("--starts", choices=("mixed", "hot", "cold"), default="mixed")
    parser.add_argument("--strict-lags", action="store_true")


def run_from_args(args: argparse.Namespace) -> dict:
    keys = ("group", "shape", "beta", "spacing", "tau", "sigma", "chains", "sweeps",
            "burn", "thin", "seed", "step", "starts", "strict_lags", "prefilter", "beta_temporal", "beta_spatial", "spacing_spatial")
    return run_study(**{key: getattr(args, key) for key in keys})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        print(json.dumps(run_from_args(args), indent=2, allow_nan=False))
    except ValueError as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
