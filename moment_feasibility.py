"""Exact truncated Hausdorff tests on one shared vector of moments."""
from fractions import Fraction as F

from gram_audit import _psd_exact, _rational


def moment_box(data, minimum):
    raw = data.get("intervals")
    if not isinstance(raw, list) or len(raw) < minimum:
        raise ValueError(f"need at least {minimum} consecutive moments starting at m_0")
    box = []
    for pair in raw:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("each interval needs [lower, upper]")
        lo, hi = map(_rational, pair)
        if not 0 <= lo <= hi:
            raise ValueError("moment enclosures must satisfy 0 <= lower <= upper")
        box.append((lo, hi))
    return box


def feasibility(box, candidate=None, *, filtered=False):
    """Prove feasibility by example, or separate the entire box with one polynomial."""
    if candidate is not None:
        if not isinstance(candidate, list) or len(candidate) != len(box):
            raise ValueError("feasible_point must have one rational per interval")
        m = list(map(_rational, candidate))
        if any(not lo <= x <= hi for x, (lo, hi) in zip(m, box)):
            raise ValueError("feasible_point outside moment intervals")
    else:
        m = [(lo + hi) / 2 for lo, hi in box]

    n = len(m) - 1
    d = n // 2
    if n % 2:
        tests = [("x", [0, 1], d+1), ("1-x", [1, -1], d+1)]
    else:
        tests = [("1", [1], d+1), ("x(1-x)", [0, 1, -1], d)]
    ranks = []
    unresolved = {"status": "moment_feasibility_unresolved"}
    failed = False
    for label, weight, size in tests:
        seq = [sum(c*m[k+i] for i, c in enumerate(weight)) for k in range(2*size-1)]
        audit = _psd_exact([seq[i:i+size] for i in range(size)])
        if audit["psd"]:
            ranks.append(audit["rank"])
            continue
        failed = True
        p = list(map(F, audit["negative_witness"]))
        # Combine repeated occurrences of m_k before maximizing over its interval.
        coeff = [F(0)] * len(m)
        for i, a in enumerate(p):
            for j, b in enumerate(p):
                for k, c in enumerate(weight):
                    coeff[i+j+k] += a*b*c
        upper = sum(c*(hi if c > 0 else lo) for c, (lo, hi) in zip(coeff, box))
        if upper < 0:
            return {"status": "infeasible_moment_data", "weight": label,
                    "polynomial": list(map(str, p)), "quadratic_upper": str(upper)}
    if failed:
        return unresolved

    if filtered:
        # A finite-energy transfer with the vacuum removed lives in (0,1).
        # Positive weights on that interval preserve the rank at each degree.
        if n % 2:
            rank = _psd_exact([m[i:i+d+1] for i in range(d+1)])["rank"]
            forced_endpoint = ranks != [rank, rank]
        else:
            forced_endpoint = ranks[1] != min(d, ranks[0])
        if forced_endpoint:
            if any(lo != hi for lo, hi in box):
                return unresolved
            return {"status": "infeasible_moment_data", "reason": "forced transfer endpoint"}
    return {"status": "feasible", "point": list(map(str, m))}
