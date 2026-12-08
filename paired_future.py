"""Exact rational certificate for paired-future conditional variances."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from block_screen import frac
from gram_audit import _psd_exact, _dot_form
from spectral_ledger import bessel_interval

KIND = "externally-enclosed-paired-future-matrices"


def _matrix(raw, name, size=None):
    if not isinstance(raw, list) or not 1 <= len(raw) <= 32:
        raise ValueError(f"{name}: expected square matrix of dimension 1..32")
    n = len(raw)
    if (size is not None and n != size) or any(
        not isinstance(row, list) or len(row) != n for row in raw
    ):
        raise ValueError(f"{name}: mismatched matrix dimension")
    m = [[frac(x) for x in row] for row in raw]
    if any(m[i][j] != m[j][i] for i in range(n) for j in range(i)):
        raise ValueError(f"{name}: matrix must be symmetric")
    return m


def grade(data, delta):
    """Condition on independently justified entrywise absolute errors."""
    delta = frac(delta)
    if not 0 < delta <= 1:
        raise ValueError("require 0 < delta <= 1")
    if not isinstance(data, dict) or data.get("kind") != KIND:
        raise ValueError(f"expected {KIND}; empirical estimates are not enclosures")
    source = data.get("form_source", "paired-future-law")
    if source not in ("paired-future-law", "selected-os-defect"):
        raise ValueError("form_source must be paired-future-law or selected-os-defect")
    g = _matrix(data.get("G"), "G")
    n = len(g)
    d = _matrix(data.get("D"), "D", n)
    errors = data.get("entry_errors", {k: [[0] * n for _ in range(n)] for k in ("G", "D")})
    if not isinstance(errors, dict) or set(errors) != {"G", "D"}:
        raise ValueError("entry_errors must supply G and D")
    eg, ed = [_matrix(errors[k], f"{k} errors", n) for k in ("G", "D")]
    if any(x < 0 for a in (eg, ed) for row in a for x in row):
        raise ValueError("entry errors must be nonnegative")
    m = [[d[i][j] - delta * g[i][j] for j in range(n)] for i in range(n)]
    e = [[ed[i][j] + delta * eg[i][j] for j in range(n)] for i in range(n)]
    reserve = [sum(row) for row in e]
    lo, hi = (
        _psd_exact([[m[i][j] + (s * reserve[i] if i == j else 0)
                     for j in range(n)] for i in range(n)])
        for s in (-1, 1)
    )
    result = {
        "status": "inconclusive",
        "delta": str(delta),
        "dimension": n,
        "certified_nonzero_probe": any(g[i][i] - eg[i][i] > 0 for i in range(n)),
        "lower_enclosure_psd": lo["psd"],
        "upper_enclosure_psd": hi["psd"],
        "form_source": source,
        "scope": ("conditional on valid entry enclosures and paired law; supplied finite span only"
                  if source == "paired-future-law" else
                  "conditional on matched selected OS forms G and D=G-C(2tau); no replica sampling"),
        "provenance": data.get("provenance"),
    }
    if lo["psd"]:
        result["status"] = "certified_comparison"
    else:
        for check in (hi, lo):
            if check["psd"]:
                continue
            v = [frac(x) for x in check["negative_witness"]]
            av = list(map(abs, v))
            bound = _dot_form(m, v) + _dot_form(e, av)
            if bound < 0:
                result.update(status="certified_negative_witness",
                              witness=list(map(str, v)),
                              worst_case_witness_quadratic_form=str(bound))
                break
    return result


def electric_benchmark(beta, steps, delta, terms=64, edges=4):
    """Centered squared normalized fundamental loop trace, electric SU(2)."""
    beta = frac(beta)
    if not 0 < beta <= 128 or not 1 <= steps <= 256 or not 1 <= terms <= 256:
        raise ValueError("require beta in (0,128], steps and terms in 1..256")
    if not 4 <= edges <= 256 or edges % 2:
        raise ValueError("require a simple even loop with 4..256 edges")
    a, b = bessel_interval(3, beta, terms)
    c, d = bessel_interval(1, beta, terms)
    clo = a / d
    chi = min(b / c, F(1))
    # (normalized fundamental trace)^2 = (1 + spin-1 character)/4.
    # For a simple (no repeated links) loop, its centered value has Haar
    # variance 1/16 and one spin-1 multiplier per edge and time step.
    den = 10**12
    # Round the per-link ratio outwards before powering it to avoid
    # growing unnecessarily large rationals in long-loop controls.
    clo = F((clo * den).__floor__(), den)
    chi = F((chi * den).__ceil__(), den)
    exponent = 2 * edges * steps
    # Binary powering with outward rounding preserves inclusion.
    def fixed_power(x, ceil):
        rr = F(1)
        n = exponent
        def round_out(value):
            scaled = value * den
            return F(scaled.__ceil__() if ceil else scaled.__floor__(), den)
        while n:
            if n & 1:
                rr = round_out(rr * x)
            n >>= 1
            if n:
                x = round_out(x * x)
        return rr

    lo = (1 - fixed_power(chi, True)) / 16
    hi = (1 - fixed_power(clo, False)) / 16
    payload = {
        "kind": KIND, "G": [["1/16"]], "D": [[(lo + hi) / 2]],
        "entry_errors": {"G": [[0]], "D": [[(hi - lo) / 2]]},
        "provenance": "SU(2) squared normalized fundamental simple-loop trace at beta_spatial=0, product-Haar electric transfer",
    }
    return dict(grade(payload, delta), beta_temporal=str(beta), steps=steps,
                beta_spatial=0, loop_edges=edges, exact_rational_D_interval=list(map(str, (lo, hi))))


def add_arguments(parser):
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--manifest", type=Path)
    group.add_argument("--electric-control", action="store_true")
    parser.add_argument("--delta", required=True)
    parser.add_argument("--beta", default="8")
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--terms", type=int, default=64)
    parser.add_argument("--edges", type=int, default=4)


def run_from_args(args):
    if args.electric_control:
        return electric_benchmark(args.beta, args.steps, args.delta, args.terms, args.edges)
    return grade(json.loads(args.manifest.read_text()), args.delta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    try:
        result = run_from_args(parser.parse_args())
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))
