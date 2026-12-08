#!/usr/bin/env python3
"""Exact small controls for the susceptibility decision tree (not Wilson evidence)."""
from fractions import Fraction as F
from itertools import combinations
from math import atanh, isclose


def isotropic_hessian_control():
    edges = tuple(map(frozenset, combinations(range(4), 2)))
    w = [int(3 not in e) for e in edges]
    for eps in (F(1, 4), F(1, 16), F(1, 256)):
        # ε times scalar projector + projector to complementary antisymmetric sector.
        H = [[eps / 6 + F(int(i == j) - int(not e & f), 2)
              for j, f in enumerate(edges)] for i, e in enumerate(edges)]
        assert sum(map(sum, H)) == 6 * eps
        assert sum(w[i]*H[i][j]*w[j] for i in range(6) for j in range(6)) == F(3, 2)*(1+eps)


def spike_control():
    print("a      curvature at equality  pressure slope bound  physical transfer gap")
    previous = None
    for k in (4, 16, 64, 256, 1024):
        a = F(1, k)
        N, c, delta = a**-3, a, a*a
        # K(0)=[[1,δ],[δ,1]]; λ−/λ+=(1−δ)/(1+δ). All assertions exact except
        # the display and independent comparison for the physical log.
        peak = N*c*c/delta
        assert peak == k**3 and delta/(N*c) == a**4
        assert 2*c == 2*a
        gap = 2*atanh(float(delta))/float(a)
        assert gap >= 2*float(a) and isclose(gap, 2*float(a), rel_tol=0.002)
        assert previous is None or gap < previous
        print(f"1/{k:<4} {int(peak):19} {str(c):>21} {gap:22.12g}")
        previous = gap


if __name__ == "__main__":
    isotropic_hessian_control()
    spike_control()
