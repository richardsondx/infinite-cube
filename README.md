# The Infinite Cube

An interactive picture of an infinite lattice, with exact spectral controls and numerical experiments motivated by the Yang–Mills mass-gap problem. **This project does not prove or disprove Yang–Mills and contains no Lean certificate.**

![Three paths approach a face, edge, and corner of the displayed cube; beside them, the free-grid energy curves distinguish massive and massless cases.](./Infinite%20Cube.png)

## Open the picture

Download or clone the repository and open [index.html](index.html) in a browser. It is a self-contained, offline visualization. Drag or use the arrow keys to rotate; try different compression scales, zoom levels, and dyadic shells. Select a **face**, **edge**, or **corner** to see what happens when one, two, or three coordinates diverge. No finite point reaches these apparent walls, and different rates of divergence can land at the same displayed edge.

The standard coordinate compression is `u = (2/π) atan(x/ℓ)`, used separately on each spatial coordinate. It is not claimed as a new mathematical construction. Gabriel’s horn inspired the visual question, not the geometry or the dynamics. A physical unit link stays a unit link even if it appears smaller near the boundary. Physical distances, lattice adjacency, and the action remain those of the unbounded model. In the 4D Euclidean picture, the interactive display is a spatial slice at fixed time.

## Run the checks

From the repository root, with Python 3:

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python exact_chart_control.py
python make_figure.py
python spectrum.py groups
python spectrum.py plaquette --group SU3 --cut 8 --electric 1 --magnetic 2
python spectrum.py batch --out local-results --seed 47 --per-config 16
python wilson4d.py --group SU2 --shape 4 4 4 4 --beta 2.5 --seed 1729 --sweeps 24 --burn 8 --hot
python wilson4d.py --group SU3 --shape 4 4 4 4 --beta 2.5 --seed 1729 --sweeps 24 --burn 8 --hot
python research/widening-plaquettes/check.py
python research/short-time-obstruction/check.py
```

- **Exact control:** Moving a packet on the infinite free grid preserves its spectral law. Widening a suitably chosen packet can expose the bottom of its spectrum. The free model is not Yang–Mills.
- **One-plaquette model:** SU(2)/SU(3) irrep calculations and numerical retained/omitted spectral brackets for one isolated plaquette. The endpoints use ordinary floating point, not certified interval arithmetic.
- **4D Wilson smoke sampler:** SU(2)/SU(3) Euclidean link matrices on a periodic regulator. The saved samples are short, correlated runs. Plaquette action is not quantum energy, and Monte Carlo sweeps are not physical time.
- **Sample results:** [results](results) contains exact translation readouts, free-grid and one-plaquette controls, two small Wilson runs, and the first 32 generated gauge-state rows. The batch command regenerates the full table.

## Research map

- [100 graded probes](research/100-probes.md): [01–40](research/probes_01_40.md), [41–80](research/probes_41_80.md), [81–100](research/probes_81_100.md). Open probes are labeled; this is not a list of solved results.
- [Widening plaquette smears](research/widening-plaquettes): a fixed-cutoff comparison for a particular Wilson trial family, with its normalization and cutoff limitations.
- [Short-time obstruction](research/short-time-obstruction): two positive model transfers can share any fixed number of microscopic-time correlation forms yet have different physical gaps. This control rules out an inference, not Yang–Mills.

The [Clay target](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) also requires construction of a nontrivial continuum theory for every compact simple gauge group. For a reconstructed theory with a unique vacuum, one route to its gap is a common strict contraction at fixed physical time on a dense family of centered states. Finite probes do not control omitted states, and a cutoff estimate that vanishes upon refinement does not establish this contraction. A gapless trial or regulator alone would not disprove the existence of a gapped continuum construction.

## Research CLI

The unified entry point is **python infinite_cube.py**. Run **python infinite_cube.py --help** for the command list.

| Command | Purpose |
|---|---|
| geometry | Check that enormous exact lattice indices can share rounded display coordinates without becoming the same vertex. |
| spectrum / batch | Calibrate on the isolated gauge plaquette and analytic infinite free-grid models. |
| wilson | Run independent finite Wilson chains and compare connected Euclidean correlations at declared physical times. |
| plan / campaign | Inspect settings, run part or all of a manifest, and resume without repeating completed jobs with identical settings and code. |
| bridge | Evaluate the conditional two-moment inequality on supplied correlations; ordinary numerical inputs are not certificates. |

Run this small reproducibility check from the repository root:

    python infinite_cube.py geometry 100000000000000000000 0 0
    python infinite_cube.py bridge --c0 1 --c2 0.5 --c4 0.25 --n 4
    python infinite_cube.py plan examples/refinement-smoke.json
    python infinite_cube.py campaign examples/refinement-smoke.json --out local-results/refinement --run-limit 2
    python infinite_cube.py campaign examples/refinement-smoke.json --out local-results/refinement
    python -m unittest discover -v

Each campaign uses deterministic, content-derived root seeds. The SQLite ledger preserves successes and failures, and exports JSON Lines. Resume skips completed jobs only if the settings, seed, and simulation source match. Use a single active writer per output directory. An interrupted unsaved job can be rerun. The smoke plan deliberately caps work and uses equal physical extents across mesh sizes; at this tiny size and fixed bare coupling it is **not** a matching of the interacting continuum scale. Edit explicit cases or use a Cartesian grid of parameter lists for larger campaigns. Run in bounded increments with **--run-limit**. More simulations can reject numerical hypotheses; they cannot prove an inequality for a dense physical state space.

For a refinement study specify the same physical observation time, move the temporal boundary out independently, increase spatial extents, set the physical scale independently as bare coupling is tuned, and check operator normalization, thermalization, uncertainty, and finite-volume artifacts. Compare prefiltered connected correlations at physical times 2σ and 2σ+τ, not the same lattice time index across spacings. Diagnostics can come back ungraded (for example, connected signal compatible with zero). Do not clip a failed ratio into a positive mass-gap estimate.

See [the algebraic refinement bridge](research/refinement-bridge/bridge.md) for what evidence would upgrade this route: alongside a first defect, control its second moment relative to the square of the first. That Wilson estimate remains unproved. The proof of the bound itself and its checks are separate from Monte Carlo.
