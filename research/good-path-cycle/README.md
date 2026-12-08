# Twelve sequential proofs-of-method checks: Wilson good paths

**Result:** No Clay proof or disproof. Twelve exact rational algebraic probes,
not twelve Wilson simulations. Each executable assertion gates its successor.
The actual weak-isotropic Wilson estimate in the preceding pass controls the
absolute transfer contribution from a *designated* rough spacetime block,
not coarse-state contraction.

## What survived

Let T be the normalized symmetric Wilson transfer at a finite regulator,
Q the orthogonal projection off its physical vacuum, and K_G the centered-in-time
path kernel restricted to a good block event. Use H=Q K_G Q for the good-path
test, or H=Q T^n Q for the full test; the former need not be positive. Given an
orthogonal projection P onto a finite physical span, write the block
decomposition of H on the vacuum-orthogonal space as

    H = [[A, B*], [B, D]].
    C = P H^2 P - A^2 = B*B.

If D <= r I, r < q, and A + C/(q-r) <= q I, then H <= q I. This is Schur
complement in qI-H and the inverse bound (qI-D)^(-1) <= (q-r)^(-1) I.
If H is Hilbert-Schmidt, one possible rigorous but usually too expensive
certificate is r = sqrt(tr H^2 - tr A^2 - 2 tr C). Without an independent
certificate of the omitted block, C may be precisely zero and D still
carry the slowest state. Even knowing all lags on a fixed span is
insufficient. An avoided mistake: if measuring H^2 for good paths, one
must concatenate two restricted intervals, with the intermediate Q,
not restrict one longer interval or measure ordinary unrestricted
doubled-lag data. A full trace must be on the correct physical space.

The more plausible infinite-volume route is to avoid a trace bound uniform
in the whole regulator Hilbert space: predeclare nested fixed-physical
spans whose matched limits are dense in the selected continuum vacuum
sector. For each fixed span first take the prescribed mesh and volume
limits on its Gram forms. The same q < 1 must work for every span **in the
limit**, with no dependence on its dimension. The finite inequalities
pass to the closure by boundedness of the limiting physical-time
semigroup. This does not prove state matching, density, Gram convergence,
or the common q. A moving orthogonal defect shows why a uniform estimate
on every direction of every finite regulator is a stronger condition,
not logically necessary for this route.

## Next test to build in Infinite Cube

Use a physical-size interior four-dimensional volume and an actual
weak-isotropic trajectory. Extend the observables from microscopic words
to loops matched at fixed *physical* sizes, with smearings, multiple shapes
and products and with distinct joint entries. Fix exact Euclidean lags,
not Markov-chain sweep counts. Estimate the unnormalized good-path bilinear
form E_pi[conj(f(X_0)) g(X_n) 1_G] with f,g centered under the full vacuum
measure pi; E[...|G] is a different quantity. Output the full and truncated
Gram forms from the same sample and separate the provable discarded error
from sampling/thermal error. A long periodic ring merely approximates
vacuum projection, so a proof mode needs a thermal error certificate or
a different exact representation. Begin by learning a slow combination
on one data set and measuring it on held-out chains. Report an inconclusive
result if no rigorous error reserve fits inside the matrix contraction
margin. Increasing samples can help that numerical stage but does not
close matching, density or continuum existence.

Reproduce with `python check.py`; the full decision chain is in
`results.json`. Neither output claims that a simulated q is a physical bound.
