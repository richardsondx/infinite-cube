# Infinite Cube instrument index

Run from the repository root after installing [requirements](../../../../requirements.txt). Each CLI row's invocation follows `python infinite_cube.py`. Built-in controls are calibration cases, not Wilson continuum evidence. A path like `data.json` denotes a user-supplied input, not a shipped file.

## Echo Atlas

Run `python3 echo_atlas/atlas.py echo_atlas/chain.json > /tmp/atlas-reading.json` and load the reading in [Echo Atlas](../../../../echo_atlas/README.md). This compares pooled and same-label spectral weights numerically on finite reversible positive chains.

## Public CLI

| Command | Use it for | Input and starting point | What the output establishes |
| --- | --- | --- | --- |
| `swap-overlap` | Compare joint and marginal swap acceptance | `swap-overlap examples/swap-overlap.json` | Exact finite table comparison only. |
| `geometry` | Check compactification versus physical coordinates | Three lattice integers; `geometry 0 1 10` | Address-to-display mapping, not dynamics. |
| `spectrum` | Check an isolated plaquette spectrum | Group, cutoff, optional electric and magnetic settings; `spectrum --group SU2 --cut 8` | A finite spectral control, not a 4D box gap. |
| `batch` | Generate many finite-state and free-field controls | Output directory, seed, cases per config; `batch --per-config 1 --out local-results/controls` | Benchmarks and simulated controls, not a Wilson bound. |
| `plan` | Audit a sweep before running | Study JSON; `plan examples/refinement-smoke.json` | Planned settings and deduplication; no measurements. |
| `campaign` | Run or resume a bounded sweep | Manifest and persistent output; `campaign examples/refinement-smoke.json --out local-results/refinement --run-limit 1` | Resumable finite Monte Carlo results; one writer per output directory. |
| `wilson` | Measure a finite periodic plaquette correlation | Group, box, couplings, spacing, lag and chains; `wilson --help` | Covariance and chain diagnostics, not vacuum or calibrated refinement. |
| `word-study` | Look for a slow combination of local gauge-invariant words | Family size, box, lag, sampling settings; `word-study --count 5 --out local-results/word-gram.json` | Finite Gram estimates, with a separately evaluated candidate direction; not a certificate for untested states. |
| `physical-loop-study` | Compare loops of matched declared physical size across grids | Study manifest; `physical-loop-study examples/physical-loop-smoke.json --plan-only` | A plan or finite cross-grid Gram estimates. A valid plan is not proof of matching phase, normalization, or continuum scale. |
| `interface-covariance` | Scan crossing faces on a periodic plane | Even side, beta, chains, count, depth, C++17 | Translation-averaged box costs, finite linear span and held-out scores only. |
| `gaussian-observation` | Scalar Gaussian observation and continuous crossings | NPZ signal and feature arrays, time, barrier | Finite prior, numerical posterior variance only |
| `layer-escape` | Test persistent plane events | SU(2), even side, window, thresholds, C++17 | Checkerboard exit proxy for rate-one box dynamics |
| `exterior-memory` | Wilson slab exterior prediction | side, width, chains, count, C++17 | Finite paired redraw scores |
| `collective-study` | Test correlated loop directions by spatial momentum | Shape, group, lag, loop width, momentum and sampling; `collective-study --help` | Finite momentum-resolved Gram diagnostics; not exhaustive over momenta or states. |
| `exceptional-energy` | Compare square-weighted event mass with paired update energy | NPZ with features, probability, replicas, rates | Empirical finite feature span |
| `gram-audit` | Test whether an entire supplied span satisfies a Gram inequality | JSON with `G0` and `Gtau`, a threshold, and exact entries for a certificate; `gram-audit --control near-null` | A finite-span certificate or counterexample with exact input; floating-point results are diagnostics. |
| `interface-variance` | Test joint SU(2) plaquette/loop combinations across an outgoing-link block seam | `interface-variance capture --help`; then `ladder` or `certify`. | Empirical candidate and holdout, geometry audit, or scoped exact threshold from external rigorous enclosures. |
| `paired-future` | Check the variance lost between independently resampled futures | Rigorous Gram enclosures or electric benchmark; `paired-future --electric-control --beta 64 --steps 2 --edges 8 --delta 1/4` | A reserve on the named finite inputs; not a uniform weak-isotropic Wilson estimate. |
| `block-screen` | Check a separator or conditional block screen | Exact finite-law table with optional `positive_energy_q`, or `block-screen --transmitted-control` | Conditional and joint finite-law results, not a Wilson separator theorem. |
| `vacuum-audit` | Account for finite-period bias or compare seam-response bounds | Externally enclosed periodic and purity data (or seam inputs); `vacuum-audit --control` | Conditional error arithmetic. It does not generate purity bounds or certify equilibration. |
| `periodic-wrap` | Remove a bounded backward-time contribution from a signed periodic test | Enclosed finite packet; `periodic-wrap examples/periodic-wrap-inconclusive.json` | Margin after a one-sided wraparound bound; unresolved input stays inconclusive. |
| `schwinger-export` | Export scalar moments or Bernstein bins | `schwinger-export schwinger_cells.json`, see [contract](../../../../EXPORT.md) | Conditional on selected inputs and supplied cell or reflected bounds. |
| `spectral-ledger` | Calibrate hidden spectral edges or grade supplied moment bounds | `twins`, `plaquette`, or externally enclosed selected moments for `grade` or [`doubling`](../../../../research/spectral-ledger/doubling.md) | An exact control or a conditional claim for the selected operator and source. |
| `bridge` | Inspect short-time two-moment defect arithmetic | Three correlations and an integer lag index; `bridge --help` | The reported defect for those inputs, not a dense-state bound. |
| `rare-bridge` | Audit a rare-boundary small-cap estimate | Size and reserve parameter; `rare-bridge --help` | A specific SU(2) bound and rare-state controls; not full block coverage. |
| `pinned-bridge` | Check boundary memory in a prescribed nonlinear slab | Side, slab depth, amplitude; `pinned-bridge --help` | A pinned stationary diagnostic, not an interacting-vacuum sample. |
| `isotropic-block-bound` | Price the contribution from rough blocks | Coupling, cell count and spacing; `isotropic-block-bound --help` | A bound on the prescribed rough component, not on smooth collective states. |
| `random-lag-bound` | Audit the anisotropic repeated-visit benchmark | Support size and waiting-time parameter; `random-lag-bound --support-links 8` | Exact conditional anisotropic arithmetic; it does not reach equal coupling. |

## Standalone research replays

These are targeted research instruments, not additional `infinite_cube.py` subcommands. Open the linked note before running: it specifies the working directory, options, inputs, and the scope of the result. A replay that reproduces a control is not a new finding. Some runs are deliberately expensive; read their settings first.

| Question | Public source and runnable entry points |
| --- | --- |
| How does the visual chart preserve physical coordinates? | Open [index.html](../../../../index.html); use `exact_chart_control.py` for exact chart controls and `make_figure.py` for the README figure. |
| Does the finite word-to-Gram workflow run end to end? | [Dense continuum smoke test](../../../../research/dense-continuum/dense-states.md): `research/dense-continuum/run-smoke.sh`. Replays the sampler/checker pipeline, not dense-state or continuum coverage. |
| Do independently selected collective directions survive, and are matched runs reliable? | [Collective ladder](../../../../research/collective-ladder/README.md): `research/collective-ladder/run.py`, `research/collective-ladder/proof_disproof_controls.py`. [Fine-grid transport](../../../../research/fine-transport/README.md): `research/fine-transport/run.py`, `research/fine-transport/electric_vacuum.py`. [Matched-loop campaign](../../../../research/matched-loop-probes/README.md): `research/matched-loop-probes/campaign.py`, `research/matched-loop-probes/check.py`. |
| Does a low positive-energy window survive spectral filtering? | [Ledger refinement](../../../../research/ledger-refinement/README.md): `research/ledger-refinement/check.py`. [Time-shifted trace](../../../../research/long-time-trace/README.md): `research/long-time-trace/hankel_check.py` (optional `--search-bits 10` with a manifest). [Spacelike trace](../../../../research/spacelike-trace/README.md): `research/spacelike-trace/check.py`, `research/spacelike-trace/radial_enclose.py`. [Short-time obstruction](../../../../research/short-time-obstruction/README.md): `research/short-time-obstruction/check.py`. |
| Is a nonzero trace or phase selection justified? | [Selected trace packet](../../../../research/selected-trace-packet/README.md): `research/selected-trace-packet/manifest.py`. [Phase filtering](../../../../research/phase-filter/README.md): `research/phase-filter/check.py`. [Same-phase comparison](../../../../research/common-phase/README.md): `research/common-phase/check.py`. |
| Can a one-sided reserve or block comparison survive omitted states? | [Paired futures](../../../../research/paired-future/README.md): `research/paired-future/isotropic_packet.py`. [Physical cover](../../../../research/physical-cover/README.md): `research/physical-cover/check.py`. [Neutral blocks](../../../../research/neutral-blocks/README.md): `research/neutral-blocks/check.py`. [Flux constraints](../../../../research/flux-localization/README.md): `research/flux-localization/check.py`. [Pin release](../../../../research/pin-release/README.md): `research/pin-release/check.py`. |
| Can transfer, seam, time-boundary or volume effects be bounded? | [Doubled period and instrument inventory](../../../../research/doubled-period/INSTRUMENTS.md): `research/doubled-period/certifier.py`, `research/doubled-period/fiber_budget.py`, `research/doubled-period/probes.py`. [Released cubes](../../../../research/released-wilson-cubes/README.md): `research/released-wilson-cubes/check.py`, `research/released-wilson-cubes/compact_square.py`. [Volume-uniform anisotropic control](../../../../research/volume-uniform-thermal/README.md): `research/volume-uniform-thermal/check.py`. [Marked seam returns](../../../../research/wilson-seam-returns/README.md): `research/wilson-seam-returns/return_control.py`. |
| Is a proposed extension faithful to the Wilson calculation? | [Plaquette curvature](../../../../research/electric-plaquette-curvature/README.md): `research/electric-plaquette-curvature/check.py`. [Widening plaquettes](../../../../research/widening-plaquettes/README.md): `research/widening-plaquettes/check.py`. [Two-moment bridge](../../../../research/refinement-bridge/bridge.md): `research/refinement-bridge/check.py`. [Good-path probes](../../../../research/good-path-cycle/README.md): `research/good-path-cycle/check.py`. [Heureka replay](../../../../research/heureka-26/README.md): `research/heureka-26/check.py`. |

For library building blocks rather than CLI workflows, start at `wilson4d.py` (lattice action), `su2_heatbath.py` and `fast_su2.py` with `fast_su2.cc` (SU(2) sampling), `loop_words.py` (state dictionary), and the matching `test_*.py` files. Public workflow flags come from the CLI help, not from module filenames.

**Maintenance:** Update the relevant row when adding or removing a CLI or standalone instrument. The inventory test catches a missing or stale entry; it does not verify scientific claims.
