"""Echo Atlas, small finite reversible-chain reader. Python 3, NumPy."""

from fractions import Fraction as F
import json, sys
import numpy as np


def positive_semidefinite(matrix):
    """Exact Schur complements. A zero diagonal requires a zero row."""
    while matrix:
        pivot, *row = matrix[0]
        if pivot < 0 or (not pivot and any(row)):
            return False
        matrix = [
            [a - (x * y / pivot if pivot else 0) for a, y in zip(rest[1:], row)]
            for x, rest in zip(row, matrix[1:])
        ]
    return True


def read_number(x):
    if type(x) not in (int, str):
        raise ValueError("use integer or rational strings")
    return F(x)


def measure(data):
    pi = list(map(read_number, data["pi"]))
    n = len(pi)
    if not 2 <= n <= 96 or min(pi) <= 0 or sum(pi) != 1:
        raise ValueError("need 2..96 positive stationary probabilities summing to one")
    P = [list(map(read_number, row)) for row in data["P"]]
    if len(P) != n or any(len(row) != n or min(row) < 0 or sum(row) != 1 for row in P):
        raise ValueError("invalid transition matrix")
    labels = data["labels"]
    f = list(map(read_number, data["signal"]))
    if len(f) != n or len(labels) != n or not all(type(x) is str for x in labels):
        raise ValueError("invalid signal or labels")
    M = [[p * x for x in row] for p, row in zip(pi, P)]
    if M != [list(row) for row in zip(*M)] or not positive_semidefinite(M):
        raise ValueError("reversible positive transfer required")
    mean = sum(p * x for p, x in zip(pi, f))
    f = [x - mean for x in f]
    norm = sum(p * x * x for p, x in zip(pi, f))
    if not norm:
        raise ValueError("constant scalar")
    # Normalize squared coordinates exactly before floating point conversion.
    v = np.array(
        [(1 if x > 0 else -1) * float(p * x * x / norm) ** 0.5 for x, p in zip(f, pi)]
    )
    A = np.sqrt(
        np.array([[float(P[i][j] * P[j][i]) for j in range(n)] for i in range(n)])
    )
    if (
        np.linalg.norm(v) < 0.99999999
        or np.linalg.norm(
            A @ np.sqrt(list(map(float, pi))) - np.sqrt(list(map(float, pi)))
        )
        > 1e-9
    ):
        raise ValueError("underresolved input")
    vals, U = np.linalg.eigh(A)
    if min(vals) < -1e-9 or max(vals) > 1 + 1e-9:
        raise ValueError("unstable numerical spectrum")
    names = sorted(set(labels))
    cols = np.column_stack([v * (np.array(labels) == k) for k in names])
    projections = U.T @ cols
    modes = []
    for x, row in zip(vals, projections):
        raw = float(sum(row) ** 2)
        tag = float(row @ row)
        if modes and abs(modes[-1][0] - x) < 1e-10:
            modes[-1][1] += raw
            modes[-1][2] += tag
        else:
            modes.append([float(np.clip(x, 0, 1)), raw, tag])
    if any(abs(sum(m[i] for m in modes) - 1) > 1e-9 for i in (1, 2)):
        raise ValueError("mass not conserved")
    # Given one future state, detailed balance reverses its transition row.
    post = [
        [sum((p for p, l in zip(row, labels) if l == k), F(0)) for k in names]
        for row in P
    ]
    recover = sum(p * max(row) for p, row in zip(pi, post))
    return dict(
        format="echo-atlas-1",
        modes=modes,
        cross_by_mode=[w - d for _, w, d in modes],
        sites=len(names),
        guess=float(recover),
        guess_exact=str(recover),
        states=n,
    )


def example(k=4, x=F(63, 64), y=F(0)):
    pairs = [(s, i) for s in (-1, 1) for i in range(k)]
    return dict(
        pi=[str(F(1, 2 * k))] * (2 * k),
        labels=[str(i) for s, i in pairs],
        signal=[s for s, i in pairs],
        P=[
            [str((1 + x * s * t) / 2 * (y * (i == j) + (1 - y) / k)) for t, j in pairs]
            for s, i in pairs
        ],
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--example"]:
        out = example()
    elif len(sys.argv) == 2:
        with open(sys.argv[1]) as f:
            out = measure(json.load(f))
    else:
        raise SystemExit(
            "Usage: python3 atlas.py INPUT.json or python3 atlas.py --example"
        )
    print(json.dumps(out, indent=2, allow_nan=False))
