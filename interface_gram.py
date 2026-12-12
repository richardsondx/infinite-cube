"""Finite buffered-variance pencils: diagnostics and conditional exact certification.

G and D are the reference variance and summed full block-update variance forms.
Sampling diagnostics are exploratory. Exact tests verify only the supplied
intervals and never establish their probability/physics provenance.
"""
from __future__ import annotations

from fractions import Fraction
import math

import numpy as np

from gram_audit import _dot_form, _float, _matrix, _psd_exact, _rational


def _symmetric(a, convert, name):
    result = _matrix(a, convert, name)
    if any(result[i][j] != result[j][i] for i in range(len(result)) for j in range(i)):
        raise ValueError(f"{name} must be exactly symmetric")
    return result


def _errors(a, n, name):
    if isinstance(a, list):
        r = _symmetric(a, _rational, name)
    else:
        r = [[_rational(a)] * n for _ in range(n)]
    if len(r) != n or any(x < 0 for row in r for x in row):
        raise ValueError(f"{name} must have dimension {n} and nonnegative radii")
    return r


def _shift(A, errors, sign):
    # For all |E_ij|≤errors_ij, |xᵀEx|≤Σ_i(Σ_j errors_ij)x_i².
    return [[x + sign * sum(errors[i]) if i == j else x for j, x in enumerate(row)]
            for i, row in enumerate(A)]


def _witness_upper(A, errors, v):
    return _dot_form(A, v) + _dot_form(errors, list(map(abs, v)))


def certify(packet, eta):
    """Verify D >= eta G on all directions, conditional on external error bounds.

    Required inputs: G, D, G_error, D_error, rigorous=true, error_provenance
    (nonempty explanation). Radii can be scalar or dense symmetric matrices;
    scalar radii apply to every entry. Supply exact integer, decimal or fraction
    strings, or JSON decimals read with parse_float=Decimal. Optional witness
    is a vector of exact values; freeze fitted vectors before collecting any
    input evidence. Invalid arithmetic inputs raise ValueError.
    """
    if not isinstance(packet, dict):
        raise ValueError("certificate packet must be an object")
    eta = _rational(eta)
    if eta < 0:
        raise ValueError("eta must be nonnegative")
    answer = {
        "eta": str(eta),
        "scope": "registered finite span, conditional on externally established enclosures",
        "physical_or_continuum_certified": False,
        "status": "uncertified",
    }
    if packet.get("kind") in ("wilson-interface-empirical-v1","wilson-interface-stationary-diagnostic-v1"):
        return dict(answer, reason="raw empirical captures cannot certify a threshold")
    provenance = packet.get("error_provenance")
    if (packet.get("rigorous") is not True or not isinstance(provenance, str)
            or not provenance.strip()):
        answer["reason"] = "explicit rigorous error bounds and their provenance are required"
        return answer
    keys = {"G", "D", "G_error", "D_error"}
    if not keys <= packet.keys():
        raise ValueError(f"missing certificate fields: {sorted(keys - packet.keys())}")
    G, D = [_symmetric(packet[name], _rational, name) for name in ("G", "D")]
    n = len(G)
    if len(D) != n:
        raise ValueError("G and D have different dimensions")
    E, F = [_errors(packet[name], n, name) for name in ("G_error", "D_error")]
    answer["error_provenance"] = provenance
    for name, matrix, error in (("G", G, E), ("D", D, F)):
        if not _psd_exact(_shift(matrix, error, +1))["psd"]:
            return dict(answer, status="invalid_enclosure",
                        reason=f"{name} upper matrix is not PSD, so no PSD form fits the bounds")
    H = [[D[i][j] - eta * G[i][j] for j in range(n)] for i in range(n)]
    radius = [[F[i][j] + eta * E[i][j] for j in range(n)] for i in range(n)]
    lower = _psd_exact(_shift(H, radius, -1))
    answer["lower_psd_check"] = lower
    if lower["psd"]:
        return dict(answer, status="certified_pass")
    supplied = packet.get("witness")
    if supplied is not None and (not isinstance(supplied, list) or len(supplied) != n):
        raise ValueError("witness must be a vector matching the matrix dimensions")
    # Worst-case upper-sign witness may be available even if midpoint is
    # inconclusive. A lower-sign candidate is only a search seed.
    options = [(supplied, "supplied"), (_psd_exact(H).get("negative_witness"), "midpoint"),
               (_psd_exact(_shift(H, radius, +1)).get("negative_witness"), "upper"),
               (lower.get("negative_witness"), "lower")]
    for candidate, source in options:
        if candidate is None:
            continue
        v = list(map(_rational, candidate))
        norm_lo = _dot_form(G, v) - _dot_form(E, list(map(abs, v)))
        threshold_hi = _witness_upper(H, radius, v)
        if norm_lo > 0 and threshold_hi < 0:
            return dict(answer, status="certified_fail", witness=[str(x) for x in v],
                        witness_source=source, witness_reference_lower=str(norm_lo),
                        witness_threshold_upper=str(threshold_hi))
    return dict(answer, status="inconclusive",
                reason="neither the full-span lower matrix nor a positive-norm witness resolves the sign")


def _as_float(value, name):
    a = np.asarray(value)
    if a.ndim != 2 or a.shape[0] == 0 or a.shape[0] != a.shape[1]:
        raise ValueError(f"{name} must be a nonempty square matrix")
    if a.dtype.kind in "OUS":
        a = np.asarray([[_float(x) for x in row] for row in a], dtype=float)
    elif a.dtype.kind in "biuf" and a.dtype.kind != "b":
        a = np.asarray(a, dtype=float)
    else:
        raise ValueError(f"{name} must be real")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must contain finite values")
    return a


def diagnose(G, D, coarse=2, *, rtol=1e-12):
    """Find an exploratory minimizer and split its variance into coarse/residual.

    The first coarse coordinates define the retained coarse span. The residual
    is its G-orthogonal complement within the registered basis, not the whole
    physical Hilbert space. Ambiguous G-null or negative directions prevent a
    numerical rank-truncated verdict; supply exact data to certify() instead.
    """
    G, D = _as_float(G, "G"), _as_float(D, "D")
    n = len(G)
    if len(D) != n:
        raise ValueError("G and D have different dimensions")
    if (not isinstance(coarse, int) or isinstance(coarse, bool)
            or coarse < 0 or not 0 < rtol < 1):
        raise ValueError("coarse must be a nonnegative integer; rtol must be in (0,1)")
    coarse = min(coarse, n)
    separate = [max(float(np.max(np.abs(a))), np.finfo(float).tiny) for a in (G, D)]
    for A, name, s in zip((G, D), ("G", "D"), separate):
        normalized = A / s
        if np.max(np.abs(normalized - normalized.T)) > rtol:
            raise ValueError(f"{name} must be symmetric within tolerance")
    scl = max(separate)
    G, D = [0.5 * (a / scl) + 0.5 * (a.T / scl) for a in (G, D)]
    gev, U = np.linalg.eigh(G)
    dev = np.linalg.eigvalsh(D)
    ans = {"status": "inconclusive", "mode": "exploratory_float64",
           "scope": "supplied finite span only", "generalized_ratio": None, "candidate": None,
           "dimension": n, "coarse_dimension": coarse, "residual_dimension": n - coarse,
           "G_min_scaled": float(gev[0]), "D_min_scaled": float(dev[0]), "common_scale": scl,
           "coarse_residual": None, "comparison_certified": False}
    if gev[0] <= rtol * max(abs(gev[-1]), abs(gev[0])):
        return dict(ans, reason="reference Gram has a null, unresolved near-null, or negative direction; no rank truncation")
    if dev[0] < -rtol * max(abs(dev[0]), abs(dev[-1])):
        return dict(ans, reason="update Gram has a negative eigenvalue beyond floating tolerance")
    W = U / np.sqrt(gev)
    WDW = W.T @ D @ W
    if not np.isfinite(WDW).all():
        return dict(ans, reason="generalized ratio is outside floating range")
    _, E = np.linalg.eigh(0.5 * (WDW + WDW.T))
    c = W @ E[:, 0]
    c /= np.max(np.abs(c))
    if c[np.argmax(np.abs(c))] < 0:
        c = -c
    numerator, denominator = float(c @ D @ c), float(c @ G @ c)
    if denominator <= 0 or not math.isfinite(numerator / denominator):
        return dict(ans, reason="unresolved candidate reference norm")
    ans.update(status="measured", candidate=c.tolist(), generalized_ratio=numerator / denominator,
               candidate_reference_scaled=denominator, candidate_update_scaled=numerator)
    if 0 < coarse < n:
        C = np.eye(n)[:, :coarse]
        R = np.vstack((-np.linalg.solve(G[:coarse, :coarse], G[:coarse, coarse:]),
                       np.eye(n - coarse)))
        h = R @ c[coarse:]
        g = c - h

        def whiten(X):
            s, A = np.linalg.eigh(X.T @ G @ X)
            if np.min(s) <= 0:
                raise ValueError("numerically unresolved residual metric")
            return X @ (A / np.sqrt(s))

        try:
            CW, RW = whiten(C), whiten(R)
            cross = CW.T @ D @ RW
            a = float(np.linalg.eigvalsh(CW.T @ D @ CW)[0])
            b = float(np.linalg.eigvalsh(RW.T @ D @ RW)[0])
            k = float(np.linalg.norm(cross, ord=2))
            ans["coarse_residual"] = {
                "coarse_reference_fraction": float(g @ G @ g) / denominator,
                "residual_reference_fraction": float(h @ G @ h) / denominator,
                "coarse_update_contribution": float(g @ D @ g) / denominator,
                "residual_update_contribution": float(h @ D @ h) / denominator,
                "cross_update_contribution": float(2 * (g @ D @ h)) / denominator,
                "coarse_min_ratio": a, "residual_min_ratio": b, "cross_operator_norm": k,
                "comparison_matrix_min": (a + b - math.hypot(a - b, 2*k)) / 2,
                "scope": "G-orthogonal decomposition within registered finite span",
            }
        except (ValueError, np.linalg.LinAlgError):
            ans["coarse_residual"] = {"status": "inconclusive", "reason": "unresolved residual metric"}
    return ans


def combine(packet, eta):
    """Check a supplied coarse/omitted-state comparison, not its analytic premises."""
    if not isinstance(packet, dict):
        raise ValueError("comparison packet must be an object")
    eta = _rational(eta)
    if eta < 0:
        raise ValueError("eta must be nonnegative")
    fields = ("coarse_lower", "omitted_lower", "cross_upper")
    if packet.get("rigorous") is not True or not all(isinstance(packet.get(k), str) and packet[k].strip()
                                                for k in ("error_provenance","coverage_reference")):
        return {"status":"uncertified","reason":"certified premises and a named coverage argument are required"}
    if not all(k in packet for k in fields):
        raise ValueError("comparison requires coarse_lower, omitted_lower, cross_upper")
    a,b,c=(_rational(packet[k]) for k in fields)
    if min(a,b,c)<0:
        raise ValueError("comparison bounds must be nonnegative")
    passes = a>=eta and b>=eta and (a-eta)*(b-eta)>=c*c
    return {"status":"conditional_pass" if passes else "inconclusive","eta":str(eta),
            "coverage_reference":packet["coverage_reference"],"error_provenance":packet["error_provenance"],
            "scope":"Only an implication from supplied bounds on a reference-orthogonal sum; "
                    "no verification of coverage, uniformity or continuum assumptions."}
