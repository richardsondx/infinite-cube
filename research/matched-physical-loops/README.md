# Matched physical-loop study

Use this command to compare **the same declared physical loops and Euclidean
times** across successively finer Wilson grids. It generates loop traces
and products, acquires all correlation cross-terms, and re-evaluates one
training-selected combination on independent holdout chains at each grid.

```sh
python infinite_cube.py physical-loop-study examples/physical-loop-smoke.json --plan-only
python infinite_cube.py physical-loop-study examples/physical-loop-smoke.json --out local-results/matched-loops.json
```

The first command validates geometry and costs without simulating. The
second saves the JSON report and also writes it to stdout. The example is a
tiny finite SU(2) smoke test, **not** a calibrated refinement trajectory or
a physically meaningful production run.

## Specify a study

- `physical_extents`: the four physical periods, in time/x/y/z order.
  `origin`: optional common spatial origin, in x/y/z order.
- `loops`: map stable names to spatial rectangles. A rectangle has a
  two-axis `plane` (e.g. `"xy"`), two physical `sides`, and an optional
  three-coordinate physical `offset` from the common origin.
- `products`: optional map from feature name to a list of loop names.
  A linear combination is learned from the full matrix, not simulated as
  a different action. SU(2) uses real normalized traces; SU(3) uses real
  and imaginary parts of the same normalized trace products.
- `tau` is the physical separation between the reference and later
  pairings. Optional `prefilter` gives lags `[0,2*prefilter,2*prefilter+tau]`.
  A sweep is an algorithm update and never a physical time unit.
- Each grid provides `spacing` or both directional spacings, plus `beta`
  or both directional bare couplings. Enter exact quantities as strings
  such as `"1/8"`. Values must divide the declared geometry without
  rounding. Invalid ordering, non-embedded loops, odd extents, and
  lags beyond half the temporal period are rejected before sampling.
  Matching geometry does **not** match the physical scale set by the
  interacting theory; choose and justify the coupling trajectory separately.
- Predeclare a contrast threshold `q` in (0,1). The report checks
  `q G0 - Gtau` **only on the frozen direction**. The sample cap is twelve
  million total site-sweeps, not a promise of statistical precision.

## Interpret the result

For each grid, the report gives the equal-time, reference, and later full
matrices, training and holdout matrices, raw chain summaries, and the
training numerical rank. The slowest-looking direction on each training
span is found by a generalized Rayleigh calculation on the positive,
numerically resolved reference eigenspace. The largest of those training
ratios selects **one** coefficient vector in the common feature coordinates.
That vector is evaluated without refitting on the holdout half of **every**
grid, including the one where it was trained. The coefficient normalization
does not change its ratio. No validation measurements or uncertainty
intervals are used to select it.

The errors are empirical: centered moments use cross-chain products, and
the delete-one jackknife removes an entire holdout chain at a time and
recomputes centering. It does not pretend that neighboring sweeps or time
origins are independent. `error_multiplier` defaults to 2, producing
sensitivity ranges, **not** confidence bounds with guaranteed coverage.
Unresolved reference norms suppress ratio reporting; a contrast that
straddles zero or has degenerate error remains inconclusive. A fine-minus-
coarse ratio uses independent per-grid holdouts and a delta-method error
propagation. A resolved contrast only describes the sampled, frozen
direction, not the entire matrix inequality. Directions discarded by
training are not checked, and scanning the holdout again destroys the
holdout interpretation.

The two-grid smoke run at the supplied seed is inconclusive on both grids
against q=3/4: point ratios about 0.587 and 0.814 straddle q across grids,
but both contrast sensitivity intervals contain zero. There is no evidence
of a mesh trend from this run.

The report does not bound initialization/equilibration bias, wraparound
or finite-temperature contamination, volume effects, observable matching
in a reconstructed theory, or continuum extrapolation. This command
samples **unrestricted** Wilson paths; it does not implement a rough-block
restriction. Rigorous finite Gram errors supplied from a separate method
can instead be checked with `gram-audit`. The proof still requires a
uniform physical-time bound on a matched dense family in a nontrivial
continuum theory.
