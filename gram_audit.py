"""Finite real Gram diagnostics and exact rational PSD verification (not continuum certificates)."""
from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np


def _rational(value):
    # JSON decimals are parsed as Decimal, not binary64. Float inputs from Python
    # are rejected in exact mode rather than silently certifying a different matrix.
    if isinstance(value, bool) or not isinstance(value, (int, str, Decimal, Fraction)):
        raise ValueError("exact entries must be integers, decimal/rational strings, or JSON decimals")
    try:
        return Fraction(value)
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError(f"invalid rational entry: {value!r}") from exc


def _matrix(rows, convert, name):
    if not isinstance(rows, list) or not rows or any(
        not isinstance(row, list) or len(row) != len(rows) for row in rows
    ):
        raise ValueError(f"{name} must be a nonempty square matrix")
    return [[convert(value) for value in row] for row in rows]


def _data(payload, convert):
    if not isinstance(payload, dict) or not {"G0", "Gtau"} <= payload.keys():
        raise ValueError("input must be an object with G0 and Gtau matrices")
    a, b = (_matrix(payload[key], convert, key) for key in ("G0", "Gtau"))
    if len(a) != len(b):
        raise ValueError("G0 and Gtau must have the same dimension")
    return a, b


def _dot_form(a, v):
    return sum((v[i]*x*v[j] for i, row in enumerate(a) for j,x in enumerate(row)), Fraction(0))


def _psd_exact(original):
    """Exact Schur elimination tracking a negative quadratic-form witness."""
    a = [row[:] for row in original]
    dim = len(a)
    basis = [[Fraction(i == j) for j in range(dim)] for i in range(dim)]
    pivots = []
    rank = 0
    while a:
        d = a[0][0]
        pivots.append(str(d))
        if d < 0 or (d == 0 and any(a[0][1:])):
            if d < 0:
                v = basis[0]
            else:
                k = next(j for j,x in enumerate(a[0]) if x)
                c = -(a[k][k] + 1)/(2*a[0][k])
                v = [basis[k][j] + c*basis[0][j] for j in range(dim)]
            value = _dot_form(original, v)
            assert value < 0  # verify every reconstructed witness in the original coordinates
            return {"psd": False, "pivots": pivots, "negative_witness": [str(x) for x in v],
                    "quadratic_form": str(value)}
        if d:
            rank += 1
            coeff = [x / d for x in a[0][1:]]
            new_basis = [[x-c*y for x,y in zip(v,basis[0])] for v,c in zip(basis[1:], coeff)]
            a = [[a[i][j]-a[i][0]*coeff[j-1] for j in range(1,len(a))] for i in range(1,len(a))]
            basis = new_basis
        else:
            a = [row[1:] for row in a[1:]]
            basis = basis[1:]
    return {"psd": True, "rank": rank, "nullity": dim-rank, "pivots": pivots}


def audit_exact(payload, q=1):
    a,b = _data(payload, _rational)
    q = _rational(q)
    if not 0 <= q <= 1:
        raise ValueError("q must be between 0 and 1 inclusive")
    for m,name in ((a,"G0"),(b,"Gtau")):
        if any(m[i][j] != m[j][i] for i in range(len(m)) for j in range(i)):
            raise ValueError(f"{name} must be exactly symmetric")
    d = [[q*x-y for x,y in zip(ar,br)] for ar,br in zip(a,b)]
    checks = {name:_psd_exact(m) for name,m in (("G0",a),("Gtau",b),("qG0_minus_Gtau",d))}
    result={"mode":"exact_rational", "scope":"supplied finite matrices only; no physical or continuum claim",
            "q":str(q), "dimension":len(a), "checks":checks,
            "comparison_certified":all(c["psd"] for c in checks.values()),
            "direction_space":"all real coefficients, including exact null and near-null directions"}
    if "relative_errors" in payload:
        errors=payload["relative_errors"]
        if not isinstance(errors,dict) or set(errors)!={"G0","Gtau"}:
            raise ValueError("relative_errors must specify G0 and Gtau")
        e0,et=map(_rational,(errors["G0"],errors["Gtau"]))
        if not 0<=e0<1 or not 0<=et:
            raise ValueError("require 0 <= G0 error < 1 and nonnegative Gtau error")
        reserve=e0*q+et
        m=[[(q-reserve)*x-y for x,y in zip(ar,br)] for ar,br in zip(a,b)]
        check=_psd_exact(m)
        result["relative_margin"]={"status":"conditional on separately proved Loewner bounds",
            "required_reserved_margin":str(reserve),"test":check,
            "transfers_if_error_premises_proved":bool(result["comparison_certified"] and check["psd"]),
            "meaning":"The true-matrix errors at both lags must be bounded on both sides relative to the supplied G0."}
    return result


def _float(value):
    try:
        if isinstance(value,bool):
            raise ValueError
        x = float(Fraction(value)) if isinstance(value,str) else float(value)
    except (TypeError,ValueError,OverflowError,ZeroDivisionError) as exc:
        raise ValueError(f"invalid finite real entry: {value!r}") from exc
    if not math.isfinite(x):
        raise ValueError("entries must be finite")
    return x


def _eig_record(matrix, threshold):
    eigen, vectors = np.linalg.eigh(matrix)
    return {"min_eigenvalue_scaled":float(eigen[0]),
            "negative_eigenvalues_beyond_tolerance":int(np.count_nonzero(eigen < -threshold)),
            "min_direction_euclidean_unit":vectors[:,0].tolist(),
            "min_direction_quadratic_form_scaled":float(vectors[:,0] @ matrix @ vectors[:,0])}


def audit_float(payload, q=1, rtol=1e-12):
    a,b = (np.array(m,dtype=float) for m in _data(payload,_float))
    q = _float(q)
    if not 0 <= q <= 1:
        raise ValueError("q must be between 0 and 1 inclusive")
    if not math.isfinite(rtol) or not 0 < rtol < 1:
        raise ValueError("rtol must be between 0 and 1, exclusive")
    # An entrywise common scaling avoids overflow while keeping the forms comparable.
    scale = float(max(np.max(np.abs(a)),np.max(np.abs(b))))
    if not scale:
        scale = 1.
    a /= scale
    b /= scale
    for m,name in ((a,"G0"),(b,"Gtau")):
        if np.max(np.abs(m-m.T)) > rtol*np.max(np.abs(m)):
            raise ValueError(f"{name} is not symmetric within rtol")
    a = .5*a+.5*a.T
    b = .5*b+.5*b.T
    d = q*a-b
    aval, u = np.linalg.eigh(a)
    anorm = float(np.max(np.abs(aval)))
    bnorm = float(np.linalg.norm(b,ord=2))
    tau_a = rtol*anorm
    pos = aval > tau_a
    retained = u[:,pos]
    excluded = u[:,~pos]  # includes negative directions, recorded separately below
    if excluded.shape[1]:
        coupling = b @ excluded
        leak = float(np.linalg.norm(coupling,ord=2))
        cross = float(np.linalg.norm(retained.T @ coupling,ord=2)) if retained.shape[1] else 0.
        internal = float(np.linalg.norm(excluded.T @ coupling,ord=2))
    else:
        leak = cross = internal = 0.
    data = {"mode":"exploratory_float64", "scope":"supplied finite matrices only; no rigorous certificate",
            "q":q, "rtol":rtol, "dimension":len(a), "common_entry_scale":scale,
            "retained_rank":int(np.count_nonzero(pos)), "excluded_dimension":int(np.count_nonzero(~pos)),
            "G0_rank_threshold_scaled":tau_a,
            "checks":{name:_eig_record(m,rtol*thresh) for name,m,thresh in
                      (("G0",a,anorm),("Gtau",b,bnorm),("qG0_minus_Gtau",d,max(q*anorm,bnorm)))},
            "Gtau_on_excluded_G0_directions_relative":leak/bnorm if bnorm else 0.,
            "excluded_cross_coupling_relative":cross/bnorm if bnorm else 0.,
            "excluded_internal_coupling_relative":internal/bnorm if bnorm else 0.,
            "generalized_max_on_retained":None,
            "comparison_certified":False,
            "warnings":[]}
    if np.any(~pos):
        data["warnings"].append("Rank-truncated result excludes some directions; small Gram eigenvalues need not be exact zero.")
    if bnorm and leak/bnorm > rtol:
        data["warnings"].append("Later form leaks onto numerically excluded initial directions; no full-space inference from retained generalized eigenvalues.")
    if any(x["negative_eigenvalues_beyond_tolerance"] for x in data["checks"].values()):
        data["warnings"].append("A negative direction was found beyond floating tolerance; use the supplied direction or exact input to verify it.")
    if retained.shape[1]:
        # Divide by a further scalar threshold in the eigenvalue problem, so a
        # scale shift of all coefficients is immaterial to the returned ratio.
        roots = np.sqrt(aval[pos])
        with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
            w = (retained.T @ b @ retained)/roots[:,None]/roots[None,:]
        if np.all(np.isfinite(w)):
            eigen, vec = np.linalg.eigh(.5*w+.5*w.T)
            coeff = retained @ (vec[:,-1]/roots)
            coeff /= np.max(np.abs(coeff))
            coeff /= np.linalg.norm(coeff)
            denom = float(coeff @ a @ coeff)
            num = float(coeff @ b @ coeff)
            ratio = num/denom if denom > 0 else None
            data["generalized_max_on_retained"] = {
                "eigenvalue":float(eigen[-1]) if np.isfinite(eigen[-1]) else None, "direction_euclidean_unit":coeff.tolist(),
                "G0_quadratic_form_scaled":denom,"Gtau_quadratic_form_scaled":num,
                "direct_rayleigh_quotient":ratio if ratio is not None and math.isfinite(ratio) else None}
        else:
            data["warnings"].append("Initial/later scale ratio exceeds float range; generalized estimate unavailable.")
    return data


def masked_near_null_control():
    eps = Fraction(1,10**20)
    def rotated(first,second):
        diag,off = (first+second)/2,(first-second)/2
        return [[str(diag),str(off)],[str(off),str(diag)]]
    payload = {"G0":rotated(Fraction(1),eps),"Gtau":rotated(Fraction(1,4),eps)}
    q = "1/2"
    return {"control":"near-null", "input":payload, "q":q,
            "why_axes_fail":"Both coordinate directions have quotient below q, but (1,-1) has quotient 1.",
            "visible_axis_quotients":[str((Fraction(1,4)+eps)/(1+eps))]*2,
            "hidden_direction":[1,-1], "hidden_exact_ratio":"1",
            "exact":audit_exact(payload,q), "float":audit_float(payload,q)}


def add_arguments(parser):
    parser.add_argument("input",type=Path,nargs="?",help="JSON containing G0 and Gtau square matrices")
    parser.add_argument("--q",default="1",help="test Gtau ≤ q G0; integer, decimal or rational string")
    parser.add_argument("--exact",action="store_true",help="verify supplied rational matrices by exact elimination")
    parser.add_argument("--rtol",type=float,default=1e-12,help="relative float rank/inertia tolerance")
    parser.add_argument("--control",choices=("near-null",),help="show built-in exact masked-direction control")


def run_from_args(args):
    if args.control:
        if args.input is not None:
            raise ValueError("--control does not take an input file")
        return masked_near_null_control()
    if args.input is None:
        raise ValueError("provide a JSON input file or --control near-null")
    payload = json.loads(args.input.read_text(),parse_float=Decimal)
    if args.exact:
        if payload.get("provenance")=="empirical-monte-carlo":
            raise ValueError("exact audit cannot certify Monte Carlo input; use the exploratory floating audit")
        return audit_exact(payload,args.q)
    return audit_float(payload,args.q,args.rtol)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    try:
        print(json.dumps(run_from_args(parser.parse_args(argv)),indent=2,allow_nan=False))
    except (OSError,ValueError,np.linalg.LinAlgError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
