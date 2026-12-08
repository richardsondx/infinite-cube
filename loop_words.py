"""Deterministic finite samples of local gauge-invariant Wilson polynomials.

Each factor is a normalized complex trace of a closed path based at one root.
Products and concatenations are separate observables; linear combinations are
represented by coefficients on a family. Conjugation is represented by reversal
with sign changes. Relative placements are encoded by out-and-back connectors;
absolute placement is a separate evaluator argument. The stage increases a
total path-length budget, not the lattice volume or physical time.

This enumeration can exhaust finite rooted trace polynomials in the limit of
its budgets. No finite prefix is the full observable or state space. Moreover,
gauge invariance on a lattice does not establish convergence, density in a
selected continuum GNS representation, or a mass gap.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import dataclass
from operator import index
from itertools import zip_longest
from typing import Iterator

import numpy as np

Path = tuple[int, ...]
Site = tuple[int, int, int, int]
ROOT: Site = (0, 0, 0, 0)
SCHEMA = "normalized-rooted-wilson-traces/v1"


def _integer(value: int) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise TypeError("Boolean values are not lattice integers")
    return index(value)


def _step(p: Site, move: int) -> Site:
    axis = abs(move) - 1
    out = list(p)
    out[axis] += 1 if move > 0 else -1
    return tuple(out)


def inverse_path(path: Path) -> Path:
    """Reverse a path with each edge inverted."""
    return tuple(-d for d in reversed(path))


def translated_path(connector: Path, path: Path) -> Path:
    """Root a placed factor via an outward connector and its reverse."""
    conn = tuple(connector)
    return conn + tuple(path) + inverse_path(conn)


@dataclass(frozen=True)
class LoopWord:
    """A product of normalized traces; inverse edge pairs cancel in each factor."""
    factors: tuple[Path, ...] = ()

    def __post_init__(self) -> None:
        factors = []
        for path in self.factors:
            path = tuple(map(_integer, path))
            reduced = []
            p = ROOT
            for d in path:
                if not 1 <= abs(d) <= 4:
                    raise ValueError("directions are ±1=Euclidean time, ±2=x, ±3=y, ±4=z")
                p = _step(p, d)
                if reduced and reduced[-1] == -d:
                    reduced.pop()
                else:
                    reduced.append(d)
            if p != ROOT:
                raise ValueError("each trace factor must close on the unbounded lattice")
            if reduced:
                factors.append(tuple(reduced))
        object.__setattr__(self, "factors", tuple(sorted(factors)))

    @property
    def bounds(self) -> tuple[Site, Site]:
        """Inclusive low/high offsets of every visited vertex, including root."""
        lo, hi = [0]*4, [0]*4
        for path in self.factors:
            p = ROOT
            for d in path:
                p = _step(p, d)
                lo = [min(x, y) for x, y in zip(lo, p)]
                hi = [max(x, y) for x, y in zip(hi, p)]
        return tuple(lo), tuple(hi)

    @property
    def total_steps(self) -> int:
        return sum(map(len, self.factors))

    def syntax(self) -> str:
        return json.dumps({"schema": SCHEMA, "factors": self.factors},
                          separators=(",", ":"), sort_keys=True)

    @property
    def id(self) -> str:
        return "ww1-" + hashlib.sha256(self.syntax().encode("ascii")).hexdigest()

    def to_dict(self) -> dict:
        lo, hi = self.bounds
        return {
            "id": self.id, "schema": SCHEMA, "factors": [list(p) for p in self.factors],
            "total_steps": self.total_steps,
            "bounds": {"lo": list(lo), "hi": list(hi)},
        }


def _closed_paths(length: int, moves: tuple[int, ...]) -> Iterator[Path]:
    """All linearly reduced rooted paths of fixed length, in stable order."""
    def walk(p: Site, path: Path, remaining: int) -> Iterator[Path]:
        if sum(map(abs, p)) > remaining:
            return
        if remaining == 0:
            yield path  # Reachable only for p == ROOT.
            return
        for d in moves:
            if not path or d != -path[-1]:
                yield from walk(_step(p, d), path + (d,), remaining - 1)
    yield from walk(ROOT, (), length)


def enumerate_words(level: int, limit: int | None = None, *,
                    spatial_only: bool = True) -> tuple[LoopWord, ...]:
    """Enumerate by total step count ≤ 2(level+1), identity first.

    Level zero is just identity. For example, level one contains plaquette
    traces. The ordering is deterministic and larger levels retain all earlier
    levels as a prefix. Give a limit for deeper levels, as size grows quickly.
    Not a linearly independent basis: trace identities/redundant placements are
    retained by design. A finite rank test should handle Gram null directions.
    """
    level = _integer(level)
    if level < 0:
        raise ValueError("level must be nonnegative")
    if limit is not None:
        limit = _integer(limit)
        if limit < 1:
            raise ValueError("limit must be positive")
    # The unrestricted list can be exponential. Keep a reproducible default
    # full-stage safety boundary rather than silently truncating an exhaust.
    if level > 4 and limit is None:
        raise ValueError("provide a finite limit above level 4")
    moves = tuple(d for k in (range(2, 5) if spatial_only else range(1, 5)) for d in (k, -k))
    words = [LoopWord()]
    if limit == 1:
        return tuple(words)
    singles: list[Path] = []

    def products(left: int, start: int = 0, prefix: tuple[Path, ...] = ()) -> Iterator[tuple[Path, ...]]:
        if left == 0:
            if len(prefix) >= 2:
                yield prefix
            return
        for i in range(start, len(singles)):
            factor = singles[i]
            if len(factor) > left:
                break
            yield from products(left - len(factor), i, prefix + (factor,))

    for grade in range(4, 2*(level+1)+1, 2):
        # Interleave longer single traces with products of shorter traces;
        # otherwise practical count limits see only single-trace probes.
        next_singles = []
        for path, factors in zip_longest(_closed_paths(grade, moves), products(grade)):
            if path is not None:
                words.append(LoopWord((path,)))
                if len(words) == limit:
                    return tuple(words)
                next_singles.append(path)
            if factors is not None:
                words.append(LoopWord(factors))
                if len(words) == limit:
                    return tuple(words)
        singles.extend(next_singles)
    return tuple(words)


def family_bounds(words) -> tuple[Site, Site]:
    """Return inclusive bounds for a set of words at one shared origin."""
    lo, hi = list(ROOT), list(ROOT)
    for word in words:
        a, b = word.bounds
        lo = [min(x, y) for x, y in zip(lo, a)]
        hi = [max(x, y) for x, y in zip(hi, b)]
    return tuple(lo), tuple(hi)


def _validate(links: np.ndarray, words, origin, allow_wrap: bool) -> Site:
    if links.ndim != 7 or links.shape[4] != 4 or links.shape[-1] != links.shape[-2] or links.shape[-1] not in (2, 3):
        raise ValueError("links shape must be (T,X,Y,Z,4,N,N) with N=2 or 3")
    if any(size < 1 for size in links.shape[:4]):
        raise ValueError("lattice extents must be positive")
    origin = tuple(map(_integer, origin))
    if len(origin) != 4 or any(not 0 <= o < d for o, d in zip(origin, links.shape[:4])):
        raise ValueError("origin must be a valid (t,x,y,z) lattice site")
    if not allow_wrap:
        lo, hi = family_bounds(words)
        if any(o+a < 0 or o+b >= d for o, a, b, d in zip(origin, lo, hi, links.shape[:4])):
            raise ValueError("word support crosses a periodic seam: choose an interior origin or explicitly allow_wrap=True")
    return origin


def _evaluate(links: np.ndarray, word: LoopWord, origin: Site, traces: dict[Path, complex]) -> complex:
    shape, n = links.shape[:4], links.shape[-1]
    value = 1+0j
    for path in word.factors:
        if path not in traces:
            p = origin
            u = np.eye(n, dtype=complex)
            for d in path:
                axis = abs(d)-1
                q = list(p)
                q[axis] = (q[axis]+(1 if d > 0 else -1)) % shape[axis]
                q = tuple(q)
                if d > 0:
                    u = u @ links[p+(axis,)]
                else:
                    u = u @ links[q+(axis,)].conj().T
                p = q
            traces[path] = complex(np.trace(u)/n)
        value *= traces[path]
    return value


def evaluate_word(links: np.ndarray, word: LoopWord, origin: Site = ROOT,
                  allow_wrap: bool = False) -> complex:
    """Normalized trace product on existing links, explicitly guarded at seams."""
    origin = _validate(links, (word,), origin, allow_wrap)
    return _evaluate(links, word, origin, {})


def evaluate_family(links: np.ndarray, words, origin: Site = ROOT,
                    allow_wrap: bool = False) -> np.ndarray:
    """Evaluate a finite family with a shared cache of repeated trace factors."""
    words = tuple(words)
    origin = _validate(links, words, origin, allow_wrap)
    traces: dict[Path, complex] = {}
    return np.asarray([_evaluate(links, word, origin, traces) for word in words], dtype=complex)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--level", type=int, default=1)
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--spacetime", action="store_true", help="allow temporal links (not equal-time words)")
    args = parser.parse_args()
    try:
        words = enumerate_words(args.level, args.count, spatial_only=not args.spacetime)
    except (ValueError, TypeError) as exc:
        parser.error(str(exc))
    print(json.dumps({"level": args.level, "spatial_only": not args.spacetime,
                      "requested_count": args.count, "count": len(words),
                      "family_bounds": family_bounds(words),
                      "words": [w.to_dict() for w in words],
                      "scope": "finite invariant probes, not a continuum dense-state certificate"}, indent=2))


if __name__ == "__main__":
    main()
