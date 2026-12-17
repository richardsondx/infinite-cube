![Infinite Cube — Interactive geometry and Wilson lattice experiments](docs/gallery/infinite-cube.svg)

[Try the cube](#try-the-cube) · [Explore instruments](#explore-instruments) · [Preview gallery](#preview-gallery) · [Run a study](#run-a-study) · [Schwinger export](#export-schwinger-data) · [Find a tool](.agents/skills/yang-mills-toolchain/SKILL.md) · [Author](#author)

**Infinite Cube** lets you rotate a spatial lattice, run finite SU(2) and SU(3) Wilson experiments, and check what the resulting measurements can establish about a spectral gap.

Start with a simple question. When two links look different in length near the edge of the cube, has their physical distance changed? The browser shows why the answer is no. The Python tools take the next step and test how physical size, time separation and lattice spacing affect the measurements.

> **Research status** — The [results](#what-we-found) give finite checks and bounds in specified regimes. The four-dimensional Yang–Mills existence and mass gap problem remains open.

## Explore instruments

| [ModeScope · The clock](modescope/) | [Surface Lab · Seam](surface_lab/seam/) | [Surface Lab · Twins](surface_lab/twins/) |
|---|---|---|
| [![Physical time and lattice steps](modescope/gallery/clock.png)](modescope/gallery/clock.png) | [![Cube wall experiment](surface_lab/gallery/seam.png)](surface_lab/gallery/seam.png) | [![Comparing partial measurements](surface_lab/gallery/twins.png)](surface_lab/gallery/twins.png) |

[Download Infinite Cube](https://github.com/richardsondx/infinite-cube/archive/refs/heads/main.zip), unzip it and open any file below in your browser. The experiments run offline. On GitHub, the file links show the source.

| Instrument | First experiment | Offline file |
|---|---|---|
| [**ModeScope**](modescope/#preview-gallery) | **Follow a fading signal.** Refine the grid, then hold elapsed time fixed. How much of the change came from the clock? | [modescope/index.html](modescope/index.html) |
| [**Surface Lab**](surface_lab/#preview-gallery) | **Take a cube apart.** Remove a wall in [Seam](surface_lab/seam/), inspect which representations contribute in [Spectrum](surface_lab/spectrum/), then see how two different laws can agree on every partial view in [Twins](surface_lab/twins/). | [surface_lab/index.html](surface_lab/index.html) |
| [**Loop Echo**](loop_echo/) | **Reverse the reveal.** Start with two independent signs. Reveal their sum first, then try their difference first. Watch the intermediate covariance flip sign. | [loop_echo/demo.html](loop_echo/demo.html) |

**[Echo Atlas](https://github.com/richardsondx/infinite-cube/tree/76128ab6019e2893961478ccc3052421bb93c235/echo_atlas) · Preview** — Does a signal return to the same place? Switch from fresh to fixed locations. The overall signal stays the same while the same-location reading changes. [Download EchoAtlas.html](https://raw.githubusercontent.com/richardsondx/infinite-cube/76128ab6019e2893961478ccc3052421bb93c235/echo_atlas/EchoAtlas.html) separately from [PR #14](https://github.com/richardsondx/infinite-cube/pull/14) and open it locally.

**Working with data?** [Test a decay bound, search for low-energy spectral weight or recover a slow collective state](#test-a-proposed-decay-bound-or-search-for-a-slow-state) with three command-line examples.

## Try the cube

[Download the repository](https://github.com/richardsondx/infinite-cube/archive/refs/heads/main.zip), unzip it, and open `index.html` in a browser. No build step or internet connection is needed.

1. **Rotate.** Drag the cube or use the arrow keys.
2. **Add shells.** Physically larger boxes crowd toward the visual boundary.
3. **Choose a face, edge, or corner.** One, two, or three coordinates run toward infinity. Compare the displayed link length with its unchanged physical length.

The display uses $u_i=(2/\pi)\arctan(x_i/\ell)$ on each spatial coordinate. No finite point reaches $u_i=\pm1$. The rendering compresses the picture but never changes the link lengths, neighbors, or equations. Exact lattice addresses are separate from floating-point screen coordinates. The cube shows a **3D spatial slice**; the Wilson simulator uses three spatial axes plus Euclidean time.

## Preview gallery

Select **Face**, **Edge** or **Corner** in the demo to reproduce these views. Click a screenshot for the full controls.

| Face | Edge | Corner |
|---|---|---|
| [![One coordinate grows](docs/gallery/face.png)](docs/gallery/face.png) | [![Two coordinates grow](docs/gallery/edge.png)](docs/gallery/edge.png) | [![Three coordinates grow](docs/gallery/corner.png)](docs/gallery/corner.png) |
| One coordinate grows | Two coordinates grow | All three coordinates grow |

<details>
<summary>Compare translation and widening in the free-grid control</summary>

![The Infinite Cube shows paths toward a face, an edge, and a corner. The adjacent plot shows how widening a free packet exposes the difference between massive and massless models.](./Infinite%20Cube.png)

</details>

## Choose an experiment

| Question | Start here |
|---|---|
| How can conditioning hide the signal? | [Exact swap comparison](#compare-swaps-before-and-after-marginalization) and [block screening](#check-a-block-screening-proof-certificate) |
| Does an interface retain a collective mode? | [Joint variance](INTERFACE_VARIANCE.md) and [held-out Fourier modes](INTERFACE.md) |
| What persists after a redraw? | [Layer escape](LAYER_ESCAPE.md) and [exterior memory](EXTERIOR_MEMORY.md) |
| Can a rare event dominate a variance? | [Gaussian observations](GAUSSIAN_OBSERVATION.md) and [exceptional energy](EXCEPTIONAL_ENERGY.md) |
| What can finite correlations tell us? | [Schwinger export](#export-schwinger-data) and [spectral witnesses](#audit-candidate-spectral-witnesses) |

The C++ samplers need a C++17 compiler. See the [instrument index](.agents/skills/yang-mills-toolchain/references/instrument-index.md) for command-specific inputs and limits.

## What we found

| Question | Result | Scope |
|---|---|---|
| Does moving a state toward an edge change its energy? | **No, under translation symmetry.** Moving the whole state preserves its entire energy distribution. An exact free-grid control checks translations as large as $10^{100}$ lattice units. | Translation changes the state’s location, not its physical size. |
| Can widening a state lower its energy toward zero? | **Yes for a free massless model.** On the same lattice, a massive model keeps a positive minimum. | The plot tests the method, not the Yang–Mills answer. |
| What can we prove for actual Wilson Yang–Mills? | The [anisotropic bridge proof](research/anisotropic-wilson/README.md) gives $r\le4^{-1/\lceil4b\rceil}$ for SU(2) at temporal coupling $b\ge1$ and spatial coupling $\beta_s\le1/(3200b)$, where $r$ is the largest nonvacuum transfer eigenvalue divided by the vacuum eigenvalue. This covers every physical state, uniformly over periodic spatial boxes of side $L\ge5$. | It does not reach equal coupling, $\beta_s=b$. The separate [plaquette transfer-defect bound](research/widening-plaquettes/README.md) uses a coefficient norm, not the physical state norm. |
| Do the original blocks reliably detect a gap? | **No.** A non-overlapping cover fails a uniform variance test even in a free model with a known mass gap. Padding the blocks makes both variance tests uniform in that free control. | The padded estimates are not established for interacting Wilson Yang–Mills. [Block-cover analysis](research/physical-cover/README.md). |
| Can the screening test falsely pass? | **Yes.** An exact control loses 99% of its fluctuation just by revealing the separator; the future then forgets 100% of the tiny remainder. Another control passes both single-probe tests while exposing a joint observable completely. The CLI checks both stages on the same law and reports a failing combination. | Exact finite input only. Sampled or coarsened Wilson walls are not certificates. [Paired audit and controls](research/block-screen/README.md#padded-separators-test-retention-and-screening-together). |
| Does a finite-grid decay certificate survive reconstruction? | Not automatically. A [bare SU(2) square loop](research/paired-future/README.md) passed a fixed-physical-time variance test on finite isotropic Wilson lattices. Its equal-time norm stayed positive while its positive-time overlap vanished under refinement. | This packet does not survive as the same nonzero, strongly continuous continuum state. Its fast decay is not evidence for a mass gap. |
| Can a renormalized probe survive and pass the test? | Yes for one [positive-time-smeared local stress trace](research/selected-trace-packet/README.md): using the assessed trace law, we certified a nonzero reflected norm and a strict short-time margin on the same selected continuum state. | This controls one packet at one short lag, not its long-time lower spectral edge or the full theory. |
| What changes when Wilson squares share links? | In the [released open-cube calculation](research/released-wilson-cubes/README.md), the exact fixed-box weak-coupling spectrum has a collective mode whose gap in lattice units shrinks with the width. | Weak coupling is taken first at fixed cell count. This is not tuned physical refinement. |
| Can one finite-volume check cover all physical states? | The [doubled-period bound](research/doubled-period/README.md) uses the same-law ratio $Z(2t)/Z(t)^2$. A ratio above $5/9$ bounds the non-vacuum squared-norm retention at time $t$ by $1/4$. The certificate passes on two released SU(2) squares at $\beta=2$ and eight time steps. | Exact connected-patch result. No uniform tuned-refinement or growing-volume bound. |
| Can a return test see the slowest finite-grid excitation? | The [three-return criterion](research/wilson-seam-returns/README.md) recovers the slowest transfer ratio from the long-time rate of three consecutive marked returns, without separately computing the vacuum eigenvalue. | Requires arbitrarily long returns on the same finite Wilson law. The accumulated seam change has no verified uniform bound along refinement. |

### What the newer checks distinguish

- **Vacuum evidence versus periodic data.** A periodic time box can show a slow transition between two excited levels even in a theory with a gapped vacuum. The resulting short-time moments can satisfy the usual positivity checks. A verified boundary-to-vacuum error is a separate input, not something the spectral checker can infer from a fit.
- **One past versus two endpoints.** The one-past variance reserve measures what remains unpredictable after conditioning on the past. Two endpoints can reveal much more: an exact gapped control has a two-endpoint reserve tending to zero. A failed two-endpoint test rejects that sufficient route, not a mass gap.
- **Connected finite models versus physical refinement.** A boundary comparison on two connected open SU(2) Wilson plaquettes can certify a time-boundary budget without assuming a spectral gap. The sufficient time depth grows sharply with weaker coupling. This is a finite benchmark, not a uniform bound for growing physical blocks.

**What would move the proof forward?** Prove one common decay bound at fixed physical time for all combinations in a dense family, along an actual weak-isotropic Wilson trajectory as the grid gets finer and the box grows. Match the renormalized observables and the limiting correlations to the **same** nontrivial reconstructed theory. For Clay, this has to work for every compact simple gauge group, with a positive constant allowed to depend on the group. No such bound has been established here. [Official Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

The [short-time controls](research/short-time-obstruction/README.md) explain why matching finitely many initial lattice steps is insufficient. The [two-moment bridge](research/refinement-bridge/bridge.md) remains a possible tool on controlled subfamilies, not a general dense-state criterion. In the other direction, gaplessness of one construction alone would not rule out a different admissible gapped construction.

### An anisotropic Wilson bound, and the open equal-coupling test

On an actual anisotropic SU(2) Wilson lattice with fixed spatial mesh and sufficiently small **nonzero spatial interaction per physical time**, a temporal-block argument gives one bound for **every** spatial box and every temporal refinement. At one physical time unit, the centered transfer norm is at most $e^{-1/258}$. This removes the volume penalty for that regime without scaling the interaction down with the size of the box. [Earlier bound and reproduction check](research/volume-uniform-thermal/README.md).

The [bridge-factor proof note](research/anisotropic-wilson/README.md) gives a wider explicit anisotropic range and credits earlier temporal-decimation work by [Borgs](https://doi.org/10.1007/BF01225259). The open test is to hold the physical box and observation time fixed while refining the spatial grid at **equal** spatial and temporal couplings. Neither anisotropic theorem establishes that test or a continuum mass gap.

## Run a study

Requires Python 3. Run these commands from the repo root:

~~~sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python infinite_cube.py --help
python infinite_cube.py plan examples/refinement-smoke.json
python infinite_cube.py campaign examples/refinement-smoke.json --out local-results/refinement
~~~

This manifest tests two meshes in SU(2) and SU(3) with the same declared physical spacetime extents and observation times. The [four completed smoke runs](results/refinement_smoke_summary.json) verify that the pipeline works. They did not resolve the refinement test or calibrate a physical continuum scale.

### Reproduce the Forge checks

~~~sh
python research/released-wilson-cubes/check.py
(cd research/doubled-period && python probes.py)
python research/doubled-period/fiber_budget.py
~~~

The [instrument inventory](research/doubled-period/INSTRUMENTS.md) separates
certified arithmetic from numerical calibrations and missing Wilson inputs.
The [midpoint-fiber bound](research/doubled-period/fiber-budget.md) specifies
what a coarse model must certify about discarded states.

### Visualization and simulations

| CLI command | What it does |
|---|---|
| `geometry` | Compare exact lattice addresses with their displayed positions in the cube. |
| `spectrum`, `batch` | Run isolated-plaquette spectral computations and free-grid controls. |
| `wilson` | Measure finite Wilson correlations at specified physical separations and report chain diagnostics. |
| `plan`, `campaign` | Inspect a parameter sweep, run bounded batches, and resume without repeating completed jobs with the same settings and source. |
| `word-study`, `physical-loop-study` | Measure full correlation matrices for loop combinations and compare matched physical probes at different mesh spacings. |
| `interface-variance`, `interface-covariance` | Test a finite span of interface observables and scan transverse Fourier modes. |
| `layer-escape`, `exterior-memory` | Measure event persistence and compare slab predictions on held-out chains. |
| `gaussian-observation`, `exceptional-energy` | Compare ordinary and square-weighted event probabilities with conditional update costs. |
| `collective-study` | Scan momentum-resolved correlation matrices and test candidate collective modes on independent runs. |

### Exact checkers and analytic controls

| CLI command | What it does |
|---|---|
| `gram-audit`, `paired-future` | Grade supplied Gram or variance inequalities with exact or rigorously enclosed inputs; distinguish a certificate, a failing direction, and an inconclusive result. |
| `schwinger-export` | Export enclosed moments or Bernstein rows from supplied bounds. |
| `periodic-wrap` | Audit finite-time wraparound effects. |
| `spectral-ledger` | Check conditional spectral-moment evidence and reproduce positive-measure controls with hidden spectral edges. |
| `vacuum-audit` | Check periodic-to-vacuum error estimates from independently justified inputs; it does not certify thermal purity from samples. |
| `swap-overlap` | Compare exact overlap and swap acceptance before and after summing hidden states. |
| `block-screen` | Check static variance and conditional screening on supplied finite laws, including cases that lose the signal during conditioning. |
| `bridge`, `rare-bridge`, `pinned-bridge`, `random-lag-bound`, `isotropic-block-bound` | Evaluate route-specific bounds and exact controls. Their hypotheses and cutoff limits matter; none is a continuum gap certificate. |

### Standalone research tools

| Run from the repository root | What it does |
|---|---|
| [Long-time trace checker](research/long-time-trace/README.md): `python research/long-time-trace/hankel_check.py --control` | Combine time-shifted states to expose low positive-energy weight; remove zero-energy weight before checking. |
| [Spacelike trace tests](research/spacelike-trace/README.md): `python research/spacelike-trace/check.py --control` and `python research/spacelike-trace/radial_enclose.py --control` | Test a low-mass band without fitting a long-time tail, and enclose the signed radial integral from rigorous input intervals. |
| [Phase filter](research/phase-filter/README.md) and [common-phase test](research/common-phase/README.md): `python research/phase-filter/check.py --control` and `python research/common-phase/check.py --control` | Budget phase-selection error and check whether several finite criteria hold in the same phase. The controls do not select a Wilson phase. |

### How to audit proof evidence

Keep four checks separate. A missing entry is **open**, not a failed experiment and not a pass.

| Check | What must be supplied |
|---|---|
| Vacuum boundary | The actual transfer, geometry, lag, and an independently justified bound on finite-time bias. |
| Physical matching | The same physical time, spatial support, volume, observable normalization, and phase assignment along the declared refinement sequence. Equal bare couplings are not enough. |
| State coverage | A nonnull tested span, with a separate bound on the omitted complement if claiming more than the tested span. |
| Spectral margin | One common positive margin on every fixed finite span of a dense family in the identified continuum theory. |

For the one-past test, let $G$ be the Gram form of centered states and $C(2t)$ their pairing after twice a fixed physical time $t$. The sufficient all-state inequality is $G-C(2t)\succeq cG$, with the same $c>0$ on every span in that theory. It implies an energy floor of $-\log(1-c)/(2t)$. A finite positive margin, a successful report, and a continuum construction are different things.

The simulation commands produce estimates, not rigorous error enclosures. The checkers certify only what follows from the exact inputs, assumptions, and model named in each report.

Edit the [example manifest](examples/refinement-smoke.json) to vary groups, mesh, box size, couplings, and chain settings. Add `--run-limit 2` to run two pending jobs at a time and repeat the command to resume. The campaign writes a SQLite checkpoint and a JSONL attempt ledger. Use one active writer per output directory.

**Directional controls:** Use both **--beta-temporal** and **--beta-spatial** for the anisotropic bare action. In the study use **--spacing-temporal** and **--spacing-spatial** (or **--spacing** for the temporal spacing of a word study) to declare the physical units separately. Those declarations do not calibrate a continuum trajectory. [Random-lag persistence benchmark](research/random-lag-persistence/README.md).

**How to read results:** Euclidean action is not quantum energy. Monte Carlo sweeps are not physical time. Finite periodic covariance is not selected-vacuum covariance, and equal bare couplings do not match physical scales. An unresolved signal stays **ungraded**.

## Audit a family of states, not just one observable

The word study builds a finite dictionary of local gauge-invariant loop words. It measures the full matrices of connected pairings at two fixed physical lags, including off-diagonal terms. A candidate direction is selected on training chains and evaluated on disjoint chains. That avoids declaring a noisy combination slow simply because we optimized it on the same samples.

~~~sh
python infinite_cube.py word-study --count 5 --out local-results/word-gram.json
python infinite_cube.py gram-audit local-results/word-gram.json --q 3/4
python infinite_cube.py gram-audit --control near-null
sh research/dense-continuum/run-smoke.sh
~~~

The [two-mesh word smoke test](results/word_refinement_smoke.json) preserved the physical lags but did not resolve the comparison. Both held-out point ratios exceeded 1; that is a diagnostic to check noise, finite regulator, and equilibration, not evidence for a slow physical state. The exact near-null control shows why per-observable tests and discarded numerical directions can miss a state: individual quotients are near 1/4, but the hidden direction has quotient 1.

- [Dense-state specification](research/dense-continuum/dense-states.md): how to define a countable exhaustion and why one common strict Gram bound, on every finite span after the correct limits, suffices. It also exhibits a genuinely gapped model where the microscopic second-moment criterion degenerates for mixtures of soft and high-energy components. Use that criterion only for controlled subfamilies.
- [Continuum construction gates](research/dense-continuum/continuum-gates.md): separate compactness and consistency from the near-collision estimates and contact terms required for reconstruction. Matching separated samples is not enough.
- **Exact mode** checks supplied real-rational matrices and their null directions. If a JSON input has separately justified relative Loewner error bounds, include them under **relative_errors** with **G0** and **Gtau** entries to check the reserved margin. Monte Carlo input is rejected by exact mode. Neither mode supplies physical input error bounds or certifies infinitely many untested states.

## Reproduce or extend the work

- [100 graded research probes](research/100-probes.md), with analytical controls, executed checks, and open questions labeled separately.
- `python exact_chart_control.py` verifies exact graph energies under large translations. `python make_figure.py` regenerates the hero figure.
- Run `python research/widening-plaquettes/check.py`, `python research/refinement-bridge/check.py`, and `python research/short-time-obstruction/check.py` to reproduce the algebra and controls.
- [Rare-block bridge controls](research/rare-bridges/README.md): why frequency alone misses rare slow states, a rigorous narrow SU(2) cluster bound, and a broad-event adversarial control.
- [Full pinned-slab control](research/pinned-bridge/README.md): endpoint curvature can persist even when every interior link moves. The pinned-bridge command checks nonlinear stationary response and a replacement test based on repeated visits.
- [Weak-isotropic rough-block bound](research/weak-isotropic-blocks/README.md): exact transfer error from discarding designated rough boxes, and a contractible-loop countercheck for local screens.
- [Sample results](results) include exact translations, free-grid controls, one-plaquette spectra, and finite Wilson output. `python infinite_cube.py batch --out local-results/controls` regenerates 2,048 one-plaquette trial states.

## Audit matched physical loops across grids

```sh
python infinite_cube.py physical-loop-study examples/physical-loop-smoke.json --out local-results/matched-loops.json
```

Keep the loop sizes, physical volume, and Euclidean times fixed while the grid gets finer. The command measures full correlation matrices for loops and their products, chooses a slow-looking combination on training chains, and evaluates that same combination on independent holdout chains at every grid. Add `--plan-only` to verify the geometry before sampling. [Report and uncertainty guide](research/matched-physical-loops/README.md).

## Export Schwinger data

The [bundled synthetic example](schwinger_cells.json) gives bounds on the real correlation throughout 23 time intervals. Export enclosed Euclidean moments or weighted Bernstein bins from the same input.

```sh
python3 infinite_cube.py schwinger-export schwinger_cells.json > moments.json
python3 infinite_cube.py schwinger-export schwinger_cells.json --bins > bins.json
```

The exact first-lag moment is 1/2. The enclosure is about 0.4763 to 0.5237. This control is gapless. Use it to check how much precision survives the conversion.

The [input contract](EXPORT.md) also covers reflected scalar queries with `--plan`. You must supply the evaluations or whole-interval bounds and justify their connection to the physical theory.

## Audit candidate spectral witnesses

### Test a proposed decay bound or search for a slow state

Run these exact synthetic examples from the repository root.

```sh
python infinite_cube.py spectral-ledger doubling examples/doubling.json --A 2 --B 1
python research/long-time-trace/hankel_check.py --manifest examples/hankel-uniform.json --degree 2 --search-bits 10
python infinite_cube.py block-screen examples/collective-slow.json
```

The [doubling test](research/spectral-ledger/doubling.md) checks a proposed bound on successive time scales. The [Hankel search](research/long-time-trace/README.md) finds positive-energy spectral weight below an energy threshold. The [block test](research/block-screen/README.md#search-the-full-finite-transfer) recovers a collective slow state. Each tool reports the scope of its evidence. None verifies the continuum reconstruction or proves a uniform Wilson estimate.

`python infinite_cube.py spectral-ledger twins --depth 12` runs an exact control with identical finite moments and opposite spectral edges. [The spectral ledger](research/spectral-ledger/README.md) separates the continuum proof target from what a finite CLI run can establish.

## Scan collective modes by momentum

`python infinite_cube.py collective-study --regression` checks exact cases where single probes miss the slow combination. [Collective study and actual Wilson smoke runs](research/collective-modes/README.md) show how to measure the full orientation matrices with independent holdout chains.

[Interface variance toolkit](INTERFACE_VARIANCE.md) probes joint block-refresh variance for shared-link SU(2) plaquettes and checks frozen directions across lattices.

## Audit sampling and thermal-to-vacuum claims

[Fine-grid transport and vacuum audit](research/fine-transport/README.md) records independent holdouts, replica round trips, time-period and spatial-volume checks. Use `python infinite_cube.py vacuum-audit --control` for exact periodic/vacuum countercontrols; ordinary Monte Carlo does not supply the external purity bounds.

## Compare swaps before and after marginalization

```sh
python infinite_cube.py swap-overlap examples/swap-overlap.json
```

In the [synthetic example](examples/swap-overlap.json), the two laws agree on row totals while favoring opposite columns within each row. Swap acceptance rises from `1/2` for joint states to `1` for rows alone.

Use `kind` equal to `exact-swap-tables`. Give `p` and `q` the same nonempty rectangular shape and state ordering. Rows index retained states and columns index hidden states. Each matrix is normalized separately. Use nonnegative integer weights or exact rational strings such as `"1/3"`, with a positive sum per matrix.

For independent draws X from p and Y from q, `swap_acceptance` sums the smaller of p(X)q(Y) and p(Y)q(X) over all pairs. Exchanging X and Y shows that it equals twice the probability of a strict weight increase plus the tie probability. The checker sorts likelihood ratios and groups ties, avoiding a quadratic table of pairs. `overlap` sums min(p,q) over individual states. Results apply only to the supplied tables. Empirical counts cannot certify the underlying law.

## Check a block-screening proof certificate

`python infinite_cube.py block-screen --control` checks the two separate inputs needed to promote block estimates to an all-direction contraction: [static variance factorization and conditional future-wall screening](research/block-screen/README.md).
Run `python infinite_cube.py block-screen --separator-control` to test whether apparent future-wall screening just comes from exposing the fluctuation through the separator first.

[Twelve adaptive Wilson screening probes](research/sector-screening/README.md) include a fixed-physical-time bound for pinned SU(2) link colors and distinguish the missing unpinned weak-isotropic estimate. Run `python infinite_cube.py block-screen --transmitted-control` to reproduce the exact two-path controls.

[Pin-release probes](research/pin-release/README.md) show why freezing microscopic neighbors can erase a fluctuation even in a massive theory. The free-field control switches to overlapping blocks of fixed physical size; the interacting Wilson estimate is still open.

[Paired-future certificate](research/paired-future/README.md): exact variance comparisons for a squared SU(2) loop, including an isotropic Wilson cutoff pass and a continuum-matching guard.

[Selected trace packet](research/selected-trace-packet/README.md): a renormalized positive-time packet that survives reconstruction and passes a short-time margin, without claiming a low-energy bound.

[Long-time trace tests](research/long-time-trace/README.md) use polynomial time filters to test positive-energy bands. The [Ward estimate](research/long-time-trace/ward-infrared.md) suppresses low-mass trace weight, without excluding it.

[Spacelike trace checker](research/spacelike-trace/README.md): a contact-cancelling spectral-band test with finite-annulus error bounds.

## Test the physical block cover

[Hard-tile and overlapping-cover controls](research/physical-cover/README.md) separate a real gap from failure of the proposed block inequality. Both finite Wilson estimates and their cutoff dependence are explicit.

## Audit wraparound in periodic correlations

`python infinite_cube.py periodic-wrap examples/periodic-wrap-inconclusive.json`
bounds backward-time contamination for a supplied finite signed-correlation
enclosure. An unresolved sign stays **inconclusive**. See the
[periodic wraparound audit](research/periodic-wraparound/README.md) for inputs
and scope; this does not certify a mass gap.

## Contribute

For a reusable instrument, visualization, or approved public research note, start with [CONTRIBUTING.md](CONTRIBUTING.md). Agents should read [AGENTS.md](AGENTS.md) first. Unpublished campaign evidence belongs in the authorized private notebook, not in this public repo.

## Citing the project

Cite the software and research toolkit as:

```bibtex
@misc{dackam2026infinitecube,
  author       = {Dackam, Richardson},
  title        = {The Infinite Cube: A Lattice Gauge Theory Research Toolkit},
  year         = {2026},
  howpublished = {GitHub repository},
  url          = {https://github.com/richardsondx/infinite-cube}
}
```

For a reproducible result, also cite the commit or release you used. Machine-readable metadata: [CITATION.cff](CITATION.cff).

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
