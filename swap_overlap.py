"""Compare exact finite swap acceptance before and after summing hidden states."""
from fractions import Fraction as F
from itertools import groupby
import json
from pathlib import Path


def _mass(value):
    if type(value) not in (int, str, F):
        raise ValueError("weights must be integers or exact rational strings")
    try:
        x = F(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid rational weight") from exc
    if x < 0:
        raise ValueError("negative weight")
    return x


def _table(rows):
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty matrix")
    if any(not isinstance(row, list) or not row or len(row) != len(rows[0])
           for row in rows):
        raise ValueError("expected equal nonzero row lengths")
    table = [[_mass(x) for x in row] for row in rows]
    total = sum(map(sum, table))
    if not total:
        raise ValueError("each law must have positive total weight")
    return [[x / total for x in row] for row in table]


def _stats(p, q):
    # X~p, Y~q. A swap increases weight iff p(X)/q(X) < p(Y)/q(Y).
    # A point with q=0 cannot be Y or win/tie as X. Skip it.
    order = sorted((a/b, a, b) for a, b in zip(p, q) if b)
    below = win = tie = F(0)
    for _, group in groupby(order, key=lambda item: item[0]):
        a = b = F(0)
        for _, x, y in group:
            a += x
            b += y
        win += below * b
        tie += a * b
        below += a
    return {"overlap": str(sum(map(min, p, q))),
            "swap_acceptance": str(2*win + tie),
            "strict_increase": str(win), "tie": str(tie)}


def grade(data):
    if (not isinstance(data, dict) or set(data) != {"kind", "p", "q"}
            or data["kind"] != "exact-swap-tables"):
        raise ValueError("expected kind exact-swap-tables and matrices p, q")
    p, q = _table(data["p"]), _table(data["q"])
    if (len(p), len(p[0])) != (len(q), len(q[0])):
        raise ValueError("matrix shapes must match")
    return {"scope": "supplied finite tables only",
            "joint": _stats([x for row in p for x in row],
                            [x for row in q for x in row]),
            "marginal": _stats(list(map(sum, p)), list(map(sum, q)))}


def add_arguments(parser):
    parser.add_argument("manifest", type=Path, help="JSON with exact finite weights")


def run_from_args(args):
    return grade(json.loads(args.manifest.read_text(encoding="utf-8")))
