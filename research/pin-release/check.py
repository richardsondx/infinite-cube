#!/usr/bin/env python3
"""Reproduce the free scalar control for microscopic pinned worldlines.

In spatial dimension three, pin every non-active spatial site's whole
worldline. The active sites must be a spatial independent set; use one
checkerboard sublattice (density 1/2). For the linear spatial-zero-mode
observable at one time, output conditional/unconditional variance both
per active fraction and including the fraction. This is a free Gaussian
control, not a statement about the Wilson action.
"""

import argparse
import json
import math


def transfer_energy(a, mass):
    """Physical energy from cosh(a E)=1+(a mass)^2/2."""
    return (2 / a) * math.asinh(a * mass / 2)


def infinite_covariance(a, mass):
    """Equal-time covariance, with precision mass² + lattice Laplacian."""
    return 1 / (mass * math.hypot(mass, 2 / a))


def periodic_covariance(a, mass, sites):
    x = sites * a * transfer_energy(a, mass) / 2
    return infinite_covariance(a, mass) / math.tanh(x)


def fourier_covariance(a, mass, sites):
    """Independent finite Fourier computation of the diagonal covariance."""
    return math.fsum(
        1 / (mass**2 + (2 / a * math.sin(math.pi * k / sites)) ** 2)
        for k in range(sites)
    ) / sites


def compare(a, mass, sites):
    pinned_mass = math.hypot(mass, math.sqrt(6) / a)
    infinite = infinite_covariance(a, pinned_mass) / infinite_covariance(a, mass)
    periodic = periodic_covariance(a, pinned_mass, sites) / periodic_covariance(
        a, mass, sites
    )
    fourier = fourier_covariance(a, pinned_mass, sites) / fourier_covariance(
        a, mass, sites
    )
    if not math.isclose(periodic, fourier, rel_tol=2e-12):
        raise ArithmeticError("finite covariance formula disagrees with Fourier sum")
    return {
        "a": a,
        "time_sites": sites,
        "physical_time_extent": sites * a,
        "physical_transfer_energy": transfer_energy(a, mass),
        "pinned_physical_transfer_energy": transfer_energy(a, pinned_mass),
        "per_active_fraction_infinite_time_ratio": infinite,
        "per_active_fraction_periodic_formula": periodic,
        "per_active_fraction_periodic_fourier_ratio": fourier,
        "periodic_formula_fourier_relative_error": abs(periodic / fourier - 1),
        "checkerboard_infinite_time_ratio": infinite / 2,
        "infinite_time_ratio_over_a": infinite / a,
    }


def macro_lower_bound(a, mass, physical_period):
    """Keep only each open cube's first Dirichlet spatial eigenmode.

    Period p in sites, p-1 active sites per axis and one pinned plane per
    period, with ambient spatial box lengths multiples of p. Bounds the
    total conditional/unconditional zero-mode variance at infinite time.
    """
    period = max(2, round(physical_period / a))
    theta = math.pi / (2 * period)
    first_mass = math.hypot(mass, math.sqrt(12) / a * math.sin(theta))
    overlap = (2 / (period * math.tan(theta)) ** 2) ** 3
    return {
        "macro_period_sites": period,
        "macro_actual_physical_period": period * a,
        "macro_infinite_time_retention_lower_bound": (
            overlap * infinite_covariance(a, first_mass) / infinite_covariance(a, mass)
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=float, default=1.0)
    parser.add_argument("--time-extent", type=float, default=16.0)
    parser.add_argument("--levels", type=int, default=9)
    parser.add_argument("--macro-period", type=float, default=4.0)
    args = parser.parse_args()
    if not (math.isfinite(args.mass) and args.mass > 0):
        parser.error("--mass must be finite and positive")
    if not (math.isfinite(args.time_extent) and 1 <= args.time_extent <= 1024):
        parser.error("--time-extent must be between 1 and 1024")
    if not 1 <= args.levels <= 14:
        parser.error("--levels must be between 1 and 14")
    if not (math.isfinite(args.macro_period) and 1 <= args.macro_period <= 1024):
        parser.error("--macro-period must be between 1 and 1024")
    rows = [
        compare(a := 2.0 ** -n, args.mass, round(args.time_extent / a))
        | macro_lower_bound(a, args.mass, args.macro_period)
        for n in range(args.levels)
    ]
    print(
        json.dumps(
            {
                "model": "free scalar, three spatial axes and one Euclidean time axis",
                "input_mass": args.mass,
                "checkerboard_active_fraction": 0.5,
                "infinite_time_limit_of_ratio_over_a": args.mass / math.sqrt(15),
                "rows": rows,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
