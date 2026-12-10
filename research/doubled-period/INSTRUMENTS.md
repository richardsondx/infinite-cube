# Instrument inventory

## The Released Wilson Cubes run (the ZIP referred to in chat)
- **Cubical incidence and spectrum checker** (`check.py`): generates the
  oriented vertex, link and face matrices directly in 2D and 3D. Checks
  boundary-of-boundary, ranks, mode multiplicities, the one-square and two-square
  formulas, and the growth of physical-width-normalized Gaussian gaps.
- **Soft-mode overlap / positive-time preparation control** (same script):
  compares the energy weights of a pooled local plaquette action before and
  after fixed physical-time filtering in the exact Gaussian family.
- **Signed spatial/temporal mark control** (same script): tests a damaging
  relative-sign cancellation, including a numerical derivative cross-check.
- **Compact SU(2) single-square operator calibrator**
  (`compact_square.py`): reconstructs the physical transfer eigenfunctions
  and reads both signed marks. It is floating point, not a certified enclosure.
- **Gauge-invariant observable constructions** (derivations, not CLI
  executables): a transported compact scalar for the softest collective mode;
  a local pooled action without a long transporter; and separately marked
  spatial and temporal Wilson kernels.
- **Filtered residual acceptance rule** (derivation, not an implementation
  in that ZIP): bounds source-matching error in the tested spectral window.
- **Sequential evidence and scope ledger**: identifies fixed geometry,
  ordered limits, falsified gluing claim, and the exact open checkpoint.
  These scripts are not automatically deployed in the public CLI.

The theorem derived in that run was the fixed-box Wilson weak-coupling
spectral formula: for a connected open N-cell-per-side spatial cube,
`lim_beta->infty lambda1/lambda0 =
 exp[-4 asinh(sqrt(8 sin²(pi/(2(N+1))))/2)]`, with beta sent to infinity
before increasing N. The proof is via operator-norm convergence to coupled
Gaussian oscillators, keeping the gauge-invariant sector, for faithful
compact simple Wilson actions. It does not rely on a fit or say that the
limit commutes with tuned refinement. We have not established literature priority.

## Added in the 50-probe continuation
- **Doubled-period all-state gate**: exact rational purity quantification;
  rejects mismatched lattice spacing, boxes, normalization, action, period,
  and physical-sector IDs. Given certified input intervals, evaluates a
  sharp sufficient finite-volume contraction threshold.
- **Theta-graph compact Wilson certificate**: exact character inequalities
  and geometric omitted-label tail; symmetric three-mark vacuum trial;
  rational Rayleigh verification; actual connected-patch full-spectrum
  comparisons and periodic purity lower enclosures. The floating grid search
  only proposes candidate trial coefficients and is not a certificate.
- **Mean midpoint-overlap gate**: converts a certified Hellinger budget
  into a purity bound; the derivation gives a full-state Wilson-law estimator
  and a second, information-based alternative. This ZIP does not include
  a tuned Wilson conditional sampler or a certified midpoint input producer.
- **Signed interpolation interval gate**: integrates certified lower bounds
  for the log-purity derivative on a contiguous common geometry. Missing or
  unmatched inputs are not treated as computed estimates.
- **Adversarial and compact control runner**: 50 ordered executable checks
  with explicit law/scope, including nine adaptive bisection steps on the
  edge of the sufficient comparison and exact negative controls.

## Earlier 100-probe campaign: recoverable executable research checks
These are grouped here to distinguish the historical ZIP from the two
new packages above. Some are mathematical controls, not production CLI
features. The original archive contains their derivations and exact scope.
- Orbits, cuts, and release: matched, cube_alignment, opposite, pressure,
  pressure-volume, rough, advance_rough, moderate, deletion, angular,
  thermal-staple, physical_prune, rare_history, flux.
- Collective representation and scale: clock_control, harmonic_clock,
  coarse_ir, gluing_gap, bounded_mixing, electric_audit, charge_conjugation,
  tensor_roadmap, fourier_occupancy, zero_mode.
- Source and spectral transfer: comparison, continuum_audit, joint_cancellation,
  moment_limit, short_shift, source_band, temporal_pair, uv_window,
  coupling_flow, square_isotropic.
- Orchestration and claim gates: init_records and referee.

## Refinement follow-up
- [Midpoint-fiber budget](fiber-budget.md) with exact arithmetic in `fiber_budget.py`: separates discarded conditional memory from coarse endpoint closure and changes of endpoint law. It tests input bounds, not a tuned sampler.
