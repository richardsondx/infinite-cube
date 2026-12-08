"""Exact arithmetic for the SU(2) interior rough-block transfer bound."""
import argparse
from fractions import Fraction as F
import json
import math


def certificate(beta, cells, spacing, *, threshold=None, windows=1):
    beta, spacing = F(beta), F(spacing)
    if not isinstance(cells, int) or cells < 1 or beta < 1 or spacing <= 0:
        raise ValueError("require integer cells >= 1, beta >= 1, and positive spacing")
    if not isinstance(windows, int) or windows < 1:
        raise ValueError("windows must be a positive integer")
    threshold = 36 / beta if threshold is None else F(threshold)
    if threshold <= 0:
        raise ValueError("threshold must be positive")
    faces = 6 * cells**2 * (cells + 1)**2
    crossing = 24 * cells * (cells + 1)**2
    free_links = 4 * cells * (cells + 1)**3 - (cells + 1)**4 + 1
    delta = threshold * beta * faces / 2 - faces - 8 * free_links - 2 * beta * crossing
    exponent = max(F(0), delta)
    return {
        "scope": "SU(2) isotropic Wilson; an interior four-dimensional cube, not a slice observable",
        "required_min_spatial_period_in_cells": max(cells + 2, 4),
        "physical_cube_side": str(cells * spacing),
        "minimum_bridge_duration": str((cells + 2) * spacing),
        "internal_plaquettes": faces,
        "crossing_plaquettes": crossing,
        "tree_gauge_free_links": free_links,
        "deficit_threshold": str(threshold),
        "bad_event_impossible": threshold > 2,
        "single_window_exp_negative_exponent": str(exponent),
        "all_bad_disjoint_windows_exp_negative_exponent": str(windows * exponent),
        "upper_bound_nontrivial": exponent > 0 or threshold > 2,
        "is_mass_gap_certificate": False,
    }


def shear_control(r):
    if not isinstance(r, int) or r < 1:
        raise ValueError("shear loop side must be a positive integer")
    # Stable even when deficits are tiny. The maximal angle change is at x1=0.
    angle = math.pi / (2 * r) * math.sin(math.pi / (2 * r))
    return {
        "loop_side_cells": r,
        "spatial_period_in_cells": 4 * r,
        "normalized_loop_trace_exact": "0",
        "maximum_plaquette_deficit_upper_exact": str(F(25, 8 * r**4)),
        "maximum_plaquette_deficit_numeric": 2 * math.sin(angle / 2)**2,
        "scope": "deterministic SU(2) configuration; not an excitation or a probability",
    }


def add_arguments(parser):
    parser.add_argument("--beta", type=F, required=True)
    parser.add_argument("--cells", type=int, required=True)
    parser.add_argument("--spacing", type=F, required=True)
    parser.add_argument("--threshold", type=F)
    parser.add_argument("--windows", type=int, default=1)
    parser.add_argument("--shear-loop-side", type=int)


def run_from_args(args):
    result = certificate(args.beta, args.cells, args.spacing,
                         threshold=args.threshold, windows=args.windows)
    if args.shear_loop_side is not None:
        result["shear_control"] = shear_control(args.shear_loop_side)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    try:
        print(json.dumps(run_from_args(parser.parse_args()), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
