"""Audit a finite periodic signed correlation with a one-sided wraparound bound."""
from __future__ import annotations
import argparse
import json
from fractions import Fraction
from pathlib import Path

KIND = "periodic-wraparound-v1"

def rational(value):
    if type(value) not in (str, int):
        raise ValueError("numeric enclosures must be rational strings or integers")
    return Fraction(value)

def interval(values):
    if not isinstance(values, list) or len(values) != 2:
        raise ValueError("signed_contrast must be [lower, upper]")
    lo, hi = map(rational, values)
    if lo > hi:
        raise ValueError("signed contrast interval is reversed")
    return lo, hi

def audit(packet):
    if not isinstance(packet, dict) or packet.get("kind") != KIND:
        raise ValueError(f"expected a {KIND} packet")
    if packet.get("scope") not in ("finite_control", "finite_periodic"):
        raise ValueError("scope must be finite_control or finite_periodic")
    geometry = packet["steps"]
    if not isinstance(geometry, dict):
        raise ValueError("steps must be a JSON object")
    names = ["circumference", "active_slab", "forward_gap", "adjoint_gap", "difference_shift", "lag"]
    T, l, r, s, h, t = (geometry[n] for n in names)
    if any(type(v) is not int for v in (T, l, r, s, h, t)):
        raise ValueError("geometry must use integer steps on one lattice clock")
    if l < 0 or min(T, r, s, h, t) < 1:
        raise ValueError("require nonnegative active slab and positive circumference, gaps and shifts")
    R = T - 2*l-r-s-2*h-2*t
    if R <= 0:
        raise ValueError("the remaining closing slab must be strictly positive; packet is not separated")
    theta = rational(packet["q_squared"])
    if not 0 < theta < 1:
        raise ValueError("q_squared must lie strictly between zero and one")
    ref = rational(packet["adjoint_correlation_upper"])
    if ref < 0:
        raise ValueError("adjoint correlation upper bound cannot be negative")
    lo, hi = interval(packet["signed_contrast"])
    bound = Fraction(4*h*h, (R+2)**2)*ref
    Flo = lo-bound
    if Flo > 0:
        status, reason = "forward_violation", "A positive margin remains after subtracting the maximum backward contribution."
    elif hi < 0:
        status, reason = "forward_negative", "The upper bound is already negative; removing a nonnegative backward contribution cannot spoil it."
    else:
        status = "inconclusive"
        reason = ("Wraparound can explain the entire certified positive margin." if lo > 0
                  else "The enclosed forward interval does not have a strict sign.")
    return dict(status=status, reason=reason, scope=packet["scope"],
                remaining_closing_steps=R, backward_upper=str(bound),
                full_signed_interval=[str(lo),str(hi)],
                forward_signed_interval=[str(Flo),str(hi)],
                enclosures_authenticated=False, continuum_verdict=None)

def no_duplicates(pairs):
    d = {}
    for k,v in pairs:
        if k in d: raise ValueError(f"duplicate JSON key: {k}")
        d[k] = v
    return d

def add_arguments(parser):
    parser.add_argument("packet", type=Path)

def run_from_args(args):
    try:
        return audit(json.loads(args.packet.read_text(encoding="utf-8"), object_pairs_hook=no_duplicates))
    except (TypeError, KeyError, ZeroDivisionError) as e:
        raise ValueError(str(e)) from e

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    ns = p.parse_args(argv)
    try:
        print(json.dumps(run_from_args(ns), indent=2))
    except (OSError, ValueError) as e:
        p.error(str(e))

if __name__ == "__main__":
    main()
