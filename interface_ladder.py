"""Compare finite empirical Wilson-interface records, without certifying a continuum trend.

Supply at least two captures in order, with the coarsest mesh (refinement) or
smallest box (volume) first. The first capture's discovery candidate is frozen
and evaluated on every holdout pencil in the identical registered basis.
Spacing is nominal; even exact geometry matching is not physical calibration.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np


KIND = "wilson-interface-empirical-v1"
_EPS = 1.e-10


def _four(value, label, broadcast=False):
    if broadcast and type(value) is int:
        value = [value] * 4
    if not isinstance(value, (tuple, list)) or len(value) != 4 or any(
        type(v) is not int or v < 1 for v in value
    ):
        raise ValueError(f"{label} must contain four positive lattice integers")
    return tuple(value)


def _positive_fraction(value, label, *, allow_zero=False):
    try:
        if isinstance(value, bool):
            raise ValueError()
        result = Fraction(str(value))
    except (TypeError, ValueError, ZeroDivisionError, OverflowError) as exc:
        raise ValueError(f"{label} must be a finite positive rational") from exc
    if result < 0 or (result == 0 and not allow_zero):
        raise ValueError(f"{label} must be {'nonnegative' if allow_zero else 'positive'}")
    return result


def _symmetric(a, n, label):
    a = np.asarray(a, dtype=float)
    if a.shape != (n, n) or not np.isfinite(a).all():
        raise ValueError(f"{label} must be a finite {n}×{n} matrix")
    size = float(np.max(np.abs(a)))
    if not np.allclose(a, a.T, rtol=_EPS, atol=_EPS * size):
        raise ValueError(f"{label} must be symmetric")
    return a / 2 + a.T / 2


def _pencil(g, d, c):
    # Normalize the basis first; the rank check shouldn't depend on units
    # independently assigned to the registered observables.
    diagonal = np.diag(g)
    if np.any(diagonal <= 0):
        raise ValueError("G has a null or negative diagonal; span unresolved")
    r = np.sqrt(diagonal)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        gp = (g / r[:, None]) / r[None, :]
        dp = (d / r[:, None]) / r[None, :]
        z = c * r
    if not all(np.isfinite(a).all() for a in (gp, dp, z)):
        raise ValueError("pencil is numerically unscalable")
    size = float(np.max(np.abs(z)))
    if size == 0:
        raise ValueError("frozen candidate is null after basis scaling")
    z /= size
    w, u = np.linalg.eigh(gp / 2 + gp.T / 2)
    if w[0] <= _EPS * max(1., float(w[-1])):
        raise ValueError("G has unresolved near-null/negative directions")
    L = u / np.sqrt(w)
    a = L.T @ dp @ L
    if not np.isfinite(a).all():
        raise ValueError("whitened pencil is not finite")
    ev = np.linalg.eigvalsh(a / 2 + a.T / 2)
    if ev[0] < -_EPS * float(np.max(np.abs(ev))):
        raise ValueError("D is not positive semidefinite")
    gnorm = float(z @ gp @ z)
    dnorm = float(z @ dp @ z)
    if not np.isfinite(gnorm) or gnorm <= 0:
        raise ValueError("candidate has no resolved positive G norm")
    if not np.isfinite(dnorm) or dnorm < 0:
        raise ValueError("candidate has invalid D energy")
    ratio = dnorm / gnorm
    original_norm = (gnorm * size) * size
    if not np.isfinite(ratio) or not np.isfinite(original_norm) or original_norm <= 0:
        raise ValueError("frozen direction ratio or G norm is not representable")
    return dict(
        frozen_candidate_ratio=ratio,
        unit_max_coefficient_G_norm_squared=original_norm,
        holdout_span_minimum_descriptive=float(ev[0]),
        standardized_G_condition=float(w[-1] / w[0]),
    )


def compare(records, mode):
    """Return an empirical ladder, or raise ValueError on invalid/incompatible input.

    The protocol and ordered registry must be identical. `geometry.width` denotes
    the square loop side in lattice sites. The window's explicit block
    owners are checked separately. Per-site metadata need not provide a physical matching certificate,
    because the output explicitly does not assert physical matching or survival.
    """
    if mode not in ("refinement", "volume"):
        raise ValueError("mode must be refinement or volume")
    if not isinstance(records, (list, tuple)) or len(records) < 2:
        raise ValueError("a ladder requires at least two records")
    first = records[0]
    try:
        registry = first["registry"]
        protocol = first["measurement"]
        conditioning = first.get("conditioning")
        if not isinstance(registry, list) or not registry or any(
            not isinstance(x, str) or not x for x in registry
        ) or len(set(registry)) != len(registry):
            raise ValueError("registry must be a nonempty list of unique labels")
        if not isinstance(protocol, str) or not protocol:
            raise ValueError("measurement protocol identifier is required")
        c = np.asarray(first["analysis"]["candidate"], dtype=float)
        n = len(registry)
        if c.shape != (n,) or not np.isfinite(c).all() or np.max(np.abs(c)) == 0:
            raise ValueError("first candidate must be a nonzero finite registry vector")
        scaled = c / np.max(np.abs(c))
        seeds, rows, raw = set(), [], []
        for row in records:
            if row["kind"] != KIND:
                raise ValueError("record is not a supported empirical Wilson capture")
            if (
                row["measurement"] != protocol or row["registry"] != registry
                or row.get("conditioning") != conditioning
            ):
                raise ValueError("measurement protocol, conditioning or ordered observable registry mismatch")
            geom = row["geometry"]
            shape = _four(geom["shape"], "shape")
            block = _four(geom["block"], "block", broadcast=True)
            width = geom["width"]
            if type(width) is not int or width < 1:
                raise ValueError("width must be a positive lattice integer")
            if any(s % b for s, b in zip(shape, block)) or width >= min(shape[1:3]):
                raise ValueError("block tiling or loop does not fit the torus")
            owners = geom["window_block_owners"]
            if not isinstance(owners, (list, tuple)) or not owners:
                raise ValueError("window block owners are required")
            blocks = tuple(s // b for s, b in zip(shape, block))
            if any(
                not isinstance(o, (list, tuple)) or len(o) != 4 or any(
                    type(x) is not int or not 0 <= x < limit for x, limit in zip(o, blocks)
                ) for o in owners
            ):
                raise ValueError("window owner outside the block torus")
            owners = tuple(sorted(tuple(o) for o in owners))
            if len(set(owners)) != len(owners):
                raise ValueError("duplicate window block owner")
            if not isinstance(geom["spacing"], str):
                raise ValueError("spacing must be an exact rational string")
            a = _positive_fraction(geom["spacing"], "spacing")
            beta = _positive_fraction(row["beta"], "beta", allow_zero=True)
            seed = row["seed"]
            if type(seed) is not int or seed in seeds:
                raise ValueError("captures need distinct integer seeds")
            seeds.add(seed)
            size, bphys = (tuple(v * a for v in v4) for v4 in (shape, block))
            raw.append((a, size, bphys, width * a, beta, owners))
            rows.append(dict(
                seed=seed, beta=str(beta), spacing=str(a),
                sampling=row.get("sampling"),
                shape=list(shape), block=list(block), width=width,
                window_block_owners=[list(o) for o in owners],
                nominal_physical_loop_side=str(width * a),
                nominal_physical_shape=list(map(str, size)),
                nominal_physical_block=list(map(str, bphys)),
                **_pencil(_symmetric(row["G"], n, "G"), _symmetric(row["D"], n, "D"), scaled),
            ))
    except (KeyError, IndexError, TypeError, OverflowError, np.linalg.LinAlgError) as exc:
        raise ValueError(f"invalid or incomplete empirical capture: {exc}") from exc
    a0, size0, bphys0, width0, beta0, owners0 = raw[0]
    previous_a, previous_size = a0, size0
    for a, size, bphys, width, beta, owners in raw[1:]:
        if bphys != bphys0 or width != width0 or owners != owners0:
            raise ValueError("nominal physical block, registered loop side or window owners mismatch")
        if mode == "refinement":
            if size != size0 or a >= previous_a:
                raise ValueError("refinement needs fixed nominal physical volume and decreasing spacing")
        elif (
            a != a0 or beta != beta0 or size == previous_size
            or any(x < y for x, y in zip(size, previous_size))
        ):
            raise ValueError("volume needs fixed spacing/coupling and increasing box sides")
        previous_a, previous_size = a, size
    return {
        "kind": "wilson-interface-ladder-empirical-v1",
        "mode": mode, "registry": registry, "measurement": protocol,
        "conditioning": conditioning,
        "scope": "nominal geometry matched; no physical calibration or proof-grade uncertainty",
        "continuum_conclusion": "not evaluated",
        "microscopic_marks_present": any(label.startswith("micro_") for label in registry),
        "observable_matching_warning": "Microscopic marks change support with spacing; identical labels do not match physical observables.",
        "frozen_candidate": c.tolist(), "frozen_from_seed": first["seed"],
        "records": rows,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=("refinement", "volume"))
    parser.add_argument("captures", nargs="+", type=Path)
    args = parser.parse_args(argv)
    try:
        result = compare([json.loads(p.read_text()) for p in args.captures], args.mode)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
