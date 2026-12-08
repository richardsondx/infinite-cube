#!/usr/bin/env python3
"""Check the finite geometry and Fourier coefficient identity, not Wilson dynamics."""
from cmath import exp
from itertools import product
from math import cos, pi


def check(n=8):
    assert n >= 4 and n % 2 == 0
    sites = list(product(range(n), repeat=3))

    def step(x, j):
        return tuple((s + (i == j)) % n for i, s in enumerate(x))

    def color(edge):
        x, j = edge
        return j, sum(s for i, s in enumerate(x) if i != j) % 2

    for j, k in ((0, 1), (0, 2), (1, 2)):
        for x in sites:
            edges = ((x, j), (step(x, j), k), (step(x, k), j), (x, k))
            assert len({color(e) for e in edges}) == 4
        for modes in ((0, 0, 0), (1, 0, 0), (1, 2, 3), (n // 2,) * 3):
            p = tuple(2 * pi * l / n for l in modes)
            incidence = {(x, d): 0j for x in sites for d in (j, k)}
            for x in sites:
                w = exp(1j * sum(o * q for o, q in zip(x, p)))
                for edge in ((x, j), (step(x, j), k), (step(x, k), j), (x, k)):
                    incidence[edge] += w
            actual = sum(abs(z)**2 for z in incidence.values()) / len(sites)
            predicted = 4 * (cos(p[j] / 2)**2 + cos(p[k] / 2)**2)
            assert abs(actual - predicted) < 1e-10, (j, k, modes, actual, predicted)
    phases = [2*pi/3, -pi/3, -pi/3, 0, 0, 0]
    assert abs(sum(phases)) < 1e-12 and sum(cos(a) < 0 for a in phases) == 1
    print("checked six-color geometry, 12 Fourier cases, and neutral-SU(2) cube sign control")


if __name__ == "__main__":
    check()
