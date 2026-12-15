#!/usr/bin/env python3
"""Audit time-filter combinations using same-witness moment intervals."""
import argparse
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from block_screen import frac
from moment_feasibility import feasibility, moment_box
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
    if not isinstance(data, dict) or data.get("kind") != "externally-enclosed-same-witness-moments":
        raise ValueError("exact moment enclosures on the same witness are required")
    q = frac(q)
    if not 0 < q < 1 or not 0 <= degree <= 31:
        raise ValueError("need 0 < q < 1 and degree in 0..31")
    intervals = moment_box(data, 2*degree+4)
    audit = feasibility(intervals, data.get("feasible_point"))
    if audit["status"] != "feasible":
        return audit
    return _threshold(data, intervals, audit, q, degree)


def _threshold(data, intervals, audit, q, degree):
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
            result.update(status="conditional_spectral_witness",
                          polynomial_coefficients=list(map(str,p)),
                          contrast_upper=str(hi),
                          filtered_band_mass_lower=str(-hi/((1-q)*sum(map(abs,p))**2)))
            break
    if result["status"] == "certified_comparison":
        result["status"] = "finite_span_pass_not_all_depth"
    result.update(moment_feasibility=audit, physical_witness_verified=False,
                  transfer_threshold=str(q), moment_variable="x=e^(-2*tau*H)", degree=degree,
                  zero_energy_removed="yes, moment functional multiplied by (1-x)^2")
    return result


def search(data, degree, bits):
    """Find strict witnesses only. An unsuccessful trial never excludes spectrum."""
    if not 1 <= bits <= 32:
        raise ValueError("search bits must be in 1..32")
    first = check(data, F(1, 2), degree)
    if "moment_feasibility" not in first:
        return first
    box = moment_box(data, 2*degree+4)
    audit = first["moment_feasibility"]
    lo, hi, best = F(0), F(1), None
    for i in range(bits):
        q = (lo + hi)/2
        trial = first if i == 0 else _threshold(data, box, audit, q, degree)
        if trial["status"] == "conditional_spectral_witness":
            lo, best = q, trial
        else:
            hi = q
    if best is None:
        best = {"status": "no_strict_witness", "physical_witness_verified": False}
    best.update(search_trials=bits, spectral_upper_bound_verified=False)
    return best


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
    assert result["status"]=="conditional_spectral_witness"
    assert F(result["filtered_band_mass_lower"]) > 0
    result["consecutive_ratios_passed"] = 3
    return result


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--control",action="store_true")
    g.add_argument("--manifest",type=Path)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--q",default="9/10")
    mode.add_argument("--search-bits",type=int,help="search for a strict transfer witness")
    p.add_argument("--degree",type=int,default=1)
    a=p.parse_args()
    try:
        if a.control:
            if a.search_bits is not None:
                p.error("--search-bits requires --manifest")
            result = control()
        else:
            data = json.loads(a.manifest.read_text(), parse_float=Decimal)
            result = (check(data, a.q, a.degree) if a.search_bits is None
                      else search(data, a.degree, a.search_bits))
        print(json.dumps(result, indent=2))
    except (ValueError,OSError) as exc:
        p.error(str(exc))
