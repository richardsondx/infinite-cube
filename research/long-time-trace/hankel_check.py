#!/usr/bin/env python3
"""Audit time-filter combinations using same-witness moment intervals."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from block_screen import frac
from paired_future import grade
from gram_audit import _psd_exact


def convolve(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def linear_range(coefficients, intervals):
    lo, hi = F(0), F(0)
    for coef, (a,b) in zip(coefficients, intervals):
        x, y = coef*a, coef*b
        lo += min(x,y)
        hi += max(x,y)
    return lo, hi


def check(data, q, degree):
    if data.get("kind") != "externally-enclosed-same-witness-moments":
        raise ValueError("exact moment enclosures on the same witness are required")
    q = frac(q)
    if not 0 < q < 1 or not 0 <= degree <= 31:
        raise ValueError("need 0 < q < 1 and degree in 0..31")
    raw = data.get("intervals")
    if not isinstance(raw, list) or len(raw) < 2*degree+4:
        raise ValueError("need raw m_0,...,m_(2 degree+3)")
    if any(not isinstance(x, list) or len(x)!=2 for x in raw):
        raise ValueError("each moment enclosure must be [lo, hi]")
    intervals = [tuple(map(frac, x)) for x in raw]
    if any(a < 0 or b < a for a,b in intervals):
        raise ValueError("moment intervals must be ordered and nonnegative")
    z = [linear_range([1,-2,1], intervals[k:k+3]) for k in range(2*degree+2)]
    d = [linear_range([1,-3,3,-1], intervals[k:k+4]) for k in range(2*degree+1)]
    centers = lambda v: [[str(sum(v[i+j])/2) for j in range(degree+1)] for i in range(degree+1)]
    radii = lambda v: [[str((v[i+j][1]-v[i+j][0])/2) for j in range(degree+1)] for i in range(degree+1)]
    result = grade({"kind":"externally-enclosed-paired-future-matrices","form_source":"selected-os-defect",
                    "provenance":data.get("provenance"),"G":centers(z),"D":centers(d),
                    "entry_errors":{"G":radii(z),"D":radii(d)}}, 1-q)
    coeff_list = []
    if result.get("witness"):
        coeff_list.append([frac(x) for x in result["witness"]])
    mid = [[sum(d[i+j])/2 - (1-q)*sum(z[i+j])/2 for j in range(degree+1)] for i in range(degree+1)]
    seed = _psd_exact(mid)
    if not seed["psd"]:
        coeff_list.append([frac(x) for x in seed["negative_witness"]])
    if "trial" in data:
        if not isinstance(data["trial"], list) or not 1 <= len(data["trial"]) <= degree+1:
            raise ValueError("trial polynomial exceeds requested degree")
        coeff_list.append(list(map(frac,data["trial"])))
    for p in coeff_list:
        if not any(p):
            continue
        # Coalesce equal moment indices before using enclosure endpoints.
        c = convolve(convolve(p,p), convolve([q,-1], [1,-2,1]))
        lo, hi = linear_range(c, intervals)
        if hi < 0:
            result.update(status="certified_positive_energy_below_threshold",
                          polynomial_coefficients=list(map(str,p)),
                          contrast_upper=str(hi),
                          filtered_band_mass_lower=str(-hi/((1-q)*sum(map(abs,p))**2)))
            break
    if result["status"] == "certified_comparison":
        result["status"] = "finite_span_pass_not_all_depth"
    result.update(transfer_threshold=str(q), moment_variable="x=e^(-2*tau*H)", degree=degree,
                  zero_energy_removed="yes, moment functional multiplied by (1-x)^2")
    return result


def control():
    q = F(9,10)
    atoms = [(F(1,10), F(999,1000)), (F(999,1000), F(1,1000)), (F(1), F(1,10))]
    m = [sum(w*x**n for x,w in atoms) for n in range(6)]
    z = [m[i]-2*m[i+1]+m[i+2] for i in range(4)]
    assert all(z[i+1] <= q*z[i] for i in range(3))
    data = {"kind":"externally-enclosed-same-witness-moments",
            "intervals":[[str(x),str(x)] for x in m],
            "provenance":"exact atomic control, not Wilson"}
    result = check(data,q,1)
    assert result["status"]=="certified_positive_energy_below_threshold"
    assert F(result["filtered_band_mass_lower"]) > 0
    result["consecutive_ratios_passed"] = 3
    return result


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--control",action="store_true")
    g.add_argument("--manifest",type=Path)
    p.add_argument("--q",default="9/10")
    p.add_argument("--degree",type=int,default=1)
    a=p.parse_args()
    try:
        print(json.dumps(control() if a.control else check(json.loads(a.manifest.read_text()),a.q,a.degree),indent=2))
    except (ValueError,OSError) as exc:
        p.error(str(exc))
