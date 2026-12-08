#!/usr/bin/env python3
"""Create rational enclosures for one actual periodic SU(2) Wilson packet."""
import argparse
from fractions import Fraction as F
import json


def manifest(mesh, beta):
    if mesh < 2 or beta < 0:
        raise ValueError("need mesh divisor >= 2 and a nonnegative isotropic coupling")
    # The proof uses a single unpinned hinge in the squared trace (see README).
    hinge = F(1, 2**20) / (1 + 6 * beta)**2
    contraction = 6 * beta / (6 * beta + 4)
    # Round the spin-coefficient envelope upward for compact reports.
    u_exact = contraction**mesh
    quantum = 10**12
    u = F((u_exact * quantum).__ceil__(), quantum)
    line = (1 - 8*u - 9*u*u) / 16
    lower = max(hinge, line)
    upper = min(F(1, 4), (1 + 8*u) / 16)
    center = (upper + lower) / 2
    radius = (upper - lower) / 2
    return {
        "kind": "externally-enclosed-paired-future-matrices",
        "provenance": {
            "law": "actual finite periodic four-dimensional SU(2) Wilson Gibbs",
            "observable": "squared half-trace of a spatial square with side one physical unit",
            "method": "analytic tilted-Haar hinge and independent side-link bounds, not sampled",
            "beta_temporal": str(beta), "beta_spatial": str(beta),
            "spacing": str(F(1, mesh)), "shape_TXYZ": [4*mesh, 2*mesh, 2*mesh, 2*mesh],
            "physical_lag": "1", "lag_steps": mesh, "loop_edge_count": 4*mesh,
            "D_and_G_lower": str(lower),
            "side_spin_product_upper": str(u),
            "G_upper": str(upper),
            "conservative_test_delta": str(lower / (2*upper)),
            "analytic_margin_lower": str(lower / upper),
            "limit_scope": "finite periodic; this is not a matched continuum trajectory",
        },
        "G": [[str(center)]], "D": [[str(center)]],
        "entry_errors": {"G": [[str(radius)]], "D": [[str(radius)]]},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mesh", type=int, required=True, help="inverse lattice spacing")
    p.add_argument("--beta", type=F, required=True, help="exact isotropic Wilson coupling")
    args = p.parse_args()
    try:
        print(json.dumps(manifest(args.mesh, args.beta), indent=2))
    except ValueError as err:
        p.error(str(err))
