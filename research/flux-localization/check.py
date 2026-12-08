#!/usr/bin/env python3
"""Analytic infrared controls; not a sampled or certified Wilson gap."""
from math import asinh, cos, hypot, pi, sin, sqrt


def variance(mass, a):
    return 1 / (mass * hypot(mass, 2 / a))


def one_row(L, a=0.25, m=1.0, diameter=2.0, colors=8):
    k = 2 * pi / L
    lattice_k = 2 * sin(a * k / 2) / a
    mu = hypot(m, lattice_k)
    physical_energy = 2 * asinh(a * mu / 2) / a
    return (L, colors * (diameter * k) ** 2 * variance(m, a) / variance(mu, a),
            physical_energy, lattice_k**2 * variance(mu, a) / variance(m, a))


def check():
    rows = [one_row(L) for L in (32, 64, 128, 256, 512, 1024)]
    caps = [row[1] for row in rows]
    assert caps[-1] < 0.002 and all(b < a / 3 for a, b in zip(caps, caps[1:]))
    assert rows[-1][2] > 0.99 and rows[-1][2] < rows[0][2]
    assert rows[-1][3] < 0.0001
    # The exact Wilson geometric control: one link diag(exp(iθ),exp(-iθ)),
    # all other links identity, four spatial plaquettes through the link.
    theta = pi / 3
    assert abs(4 * (1 - cos(theta)) - 2) < 1e-14
    print("L  retained fraction upper bound  physical E(k)  curl susceptibility / V(m)")
    for L, cap, E, chi in rows:
        print(f"{L:4} {cap:28.9g} {E:14.9f} {chi:25.9g}")
    print("scope: analytic Gaussian controls; SU(2) local trace check only")


if __name__ == "__main__":
    check()
