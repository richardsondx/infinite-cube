# Periodic wraparound audit

Run from the repository root:

    python infinite_cube.py periodic-wrap examples/periodic-wrap-inconclusive.json
    python -m unittest -v test_periodic_wrap

**What it grades:** a supplied enclosure for the real signed form
`D = G(r+2t) − q²G(r)` of one time-differenced word (or one fixed linear
combination), on one finite periodic transfer. It does not estimate the raw
inputs or certify continuum contraction. The example is a rational control,
not Wilson data.

Use step counts on the same temporal lattice. Pack two active slabs of width
`l` on a circumference `T`, use base forward gap `r`, base reversed-adjoint
gap `s`, word-difference shift `h`, and half of the comparison lag `t`.
The periodic adjoint reference is the **undifferenced** marked correlation at
gap `s`, not a ground-state measurement. Both form and reference enclosures
must use the same normalized trace and actual action, cap and word/adjoint
pair. A supplied JSON label is not evidence of provenance.

The residual closing time in steps is `R = T − 2l − r − s − 2h − 2t`.
For a backward transition with transfer eigenvalue ratio `0 < y < 1`,
reverse the two eigenstates and use the adjoint reference. The positive
backward contribution to the signed form is at most the adjoint term times
`y^R(1−y^h)^2 ≤ h² y^R(1−y)^2 ≤ 4h²/(R+2)²`. The first step uses the
upper comparison multiplier and `R > 0`; the last follows by maximizing
the elementary scalar function. Thus backward contamination is
nonnegative and no larger than this factor times the total adjoint
correlation upper bound. A closed or overlapping slab is rejected.

If the supplied full enclosure is `[L,U]` and the backward ceiling is
`B`, the forward interval is `[L−B,U]`:

- `forward_violation` only if `L−B > 0`.
- `forward_negative` if `U < 0`; subtracting nonnegative contamination
  cannot spoil an enclosed negative sign.
- `inconclusive` otherwise, including an oversized wraparound ceiling.

Negative transition energy here describes going the other way around a
finite periodic trace, not a negative-energy physical state. Exactly zero
energy changes cancel in the time difference. The open proof target remains
the forward positive-energy window below the proposed threshold, on every
registered state combination in the same continuum theory.
