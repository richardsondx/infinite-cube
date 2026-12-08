#!/usr/bin/env python3
"""Rational ratio enclosure from the assessed selected trace asymptotic."""
from fractions import Fraction as F
import json


def manifest():
    # Compact positive-time source: in units of its chosen scale:
    # t in (1,9/8), |x| <1/8. Reflection separations sit in [2,5/2]
    # and after a double shift of 2 units in [4,5].
    # For a sufficiently small scale the rescaled radial kernel ratios
    # to d^-8 lie in [3/4,5/4] on both intervals (definition of asymptotic).
    low_q = F(3, 5) * F(2, 5)**8
    high_q = F(5, 3) * F(5, 8)**8
    assert 0 < low_q < high_q < F(1, 16)
    lo, hi = 1 - high_q, 1 - low_q
    return {
        "kind": "externally-enclosed-paired-future-matrices",
        "form_source": "selected-os-defect",
        "G": [["1"]], "D": [[str((lo + hi) / 2)]],
        "entry_errors": {"G": [["0"]], "D": [[str((hi - lo) / 2)]]},
        "provenance": {
            "input": "November assessment, selected-phase Theorem 7.1 (radial stress-trace law)",
            "state": "nonnegative smooth local stress-trace packet supported at positive Euclidean time",
            "scale": "every sufficiently small fixed physical scale; threshold not numerically enclosed",
            "norm": "normalized only after proving the unnormalized selected reflected norm is positive",
            "time_lag": "one times the chosen physical scale; compares the squared norm at double lag",
            "C_double_lag_over_G_bounds": [str(low_q), str(high_q)],
            "no_finite_Wilson_replica_matching_claim": True,
        },
    }


if __name__ == "__main__":
    print(json.dumps(manifest(), indent=2))
