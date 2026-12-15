![ModeScope](banner.svg)

# ModeScope

How much of a fluctuation survives after a fixed time? ModeScope compares two signals on an interacting SU(2) block, then uses Gaussian examples to separate the effects of resolution, elapsed time and box size.

[Open the offline viewer](index.html) from a local checkout. You can also download that single file and open it in your browser. The viewer works without a server. The optional CLI uses Python 3.10+ and its standard library.

## Preview gallery

| 01 · Two tubes | 02 · Width |
|---|---|
| [![Two-tube comparison](gallery/block.png)](gallery/block.png) | [![Width comparison](gallery/width.png)](gallery/width.png) |
| **03 · Physical time** | **04 · Spectral check** |
| [![Mesh control](gallery/clock.png)](gallery/clock.png) | [![Volume control](gallery/cut.png)](gallery/cut.png) |

## Run a comparison

From the Infinite Cube root, try these commands.

```sh
python3 -m modescope block --beta 1
python3 -m modescope width --size 32
python3 -m modescope physical --size 16 --steps 4 --mass 0
python3 -m modescope moments --size 16 --steps 4 --mass 0 > moments.json
```

The last command exports six rational moment intervals for a synthetic one-atom sequence. With a separately built [EdgeScope](https://github.com/richardsondx/EdgeScope) archive, run `python3 -IS /path/to/edgescope.pyz moments moments.json`. An unresolved verdict leaves the proposed cutoff undecided.

## What the four panels measure

1. **Two tubes.** The block calculation compares symmetric and opposing combinations of four end plaquette half traces on a free 2 × 2 × 1 SU(2) block. Use integer β of 1 or 2. Read the channel intervals in billionths. Other printed moments are approximations. The displayed budget doubles the larger measured correlation and compares it with one. Passing this heuristic only warrants another test. Other functions can carry more information.
2. **Width.** The Gaussian example uses three layers with precision I + D/λ, where D is the path Laplacian and λ the lowest transverse sine eigenvalue. The centered squared-mode return is (1 + 3λ + λ²)⁻². Two steps change duration as the mesh changes.
3. **Physical time.** A scalar Gaussian control has three spatial directions, fixed-zero boundaries and stationary time. Use box side `--size`, steps per unit time `--steps`, and mass 0 or 1. Spatial and temporal mesh are equal. The centered squared-mode correlation over one unit is exp(−2kω) for k steps, with cosh ω = 1 + 6 sin²(π/(2kL)) + M²/(2k²).
4. **Spectral check.** Change the box at fixed mesh. A small box can make the massless example look gapped. This panel compares one synthetic return with 1/2. It does not run a full verifier or infer a continuum theory.

## Calculation and checks

The block routine combines four exterior faces per quadrant by central convolution and leaves four interior Wilson factors. In a character basis the disk eigenvalues are fourth powers of the single-face coefficients. A measured cap replaces one coefficient by its first or second trace moment. Multiplication by an interior weight is computed by the Gegenbauer recurrence on the three-sphere. The trace of the four successive operators sums the ring over sectors of multiplicity 2j+1. A Taylor polynomial of even degree 20 replaces each of 20 weights. The relative error per weight is at most 3^(2β) β^21/21!. The routine propagates that bound through normalization and both correlations with rational arithmetic.

Run `python3 -m unittest test_modescope` for a degree-22 cross-check, geometric controls, moment intervals and viewer regeneration checks. Run `python3 -m modescope build` to refresh the viewer. The Gaussian controls and finite Wilson block answer different questions. None supplies a proof of a Yang–Mills gap.

## Cite ModeScope

```bibtex
@misc{dackam2026modescope,
  author = {Dackam, Richardson},
  title = {ModeScope: Finite Correlation Experiments in Infinite Cube},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/modescope}
}
```

Include the revision and parameters used. [Machine-readable citation](CITATION.cff)

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
