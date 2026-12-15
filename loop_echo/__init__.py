"""Exact signed covariance increments on a finite observation space."""
from fractions import Fraction
from collections import defaultdict


def rational(value):
    if type(value) not in (int, str, Fraction):
        raise TypeError("Use integer or rational strings")
    return Fraction(value)


def trace(rows, order):
    """Rows are (positive weight, F, G, observation dict). Return exact prefix data."""
    order = tuple(order)
    if len(set(order)) != len(order):
        raise ValueError("Duplicate reveal")
    bins = defaultdict(list)
    for w, f, g, obs in rows:
        w, f, g = map(rational, (w, f, g))
        if w <= 0:
            raise ValueError("Expected positive weights")
        labels = tuple(obs[key] for key in order)
        if any(type(v) not in (str, int) for v in labels):
            raise TypeError("Use discrete string or integer labels")
        bins[()].append((w, f, g, labels))
    if not bins:
        raise ValueError("Empty law")
    mass = sum(w for w, *_ in bins[()])
    previous = None
    result = []
    for depth, key in enumerate((None,) + order):
        explained = residual = Fraction()
        children = defaultdict(list)
        for prefix, group in bins.items():
            weight = sum(w for w, *_ in group)
            x = sum(w*f for w, f, _, _ in group) / weight
            y = sum(w*g for w, _, g, _ in group) / weight
            explained += weight*x*y
            residual += sum(w*(f-x)*(g-y) for w, f, g, _ in group)
            if depth < len(order):
                for row in group:
                    children[prefix + (row[3][depth],)].append(row)
        if not depth:
            baseline = explained
            total = residual / mass
        predicted = (explained - baseline) / mass
        residual /= mass
        if predicted + residual != total:
            raise ArithmeticError("Covariance mismatch")
        delta = predicted - previous if depth else Fraction()
        result.append(dict(reveal=key, cells=len(bins), predicted=predicted,
                           residual=residual, delta=delta, total=total))
        previous = predicted
        bins = children
    return result
