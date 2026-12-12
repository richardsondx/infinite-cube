# Joint SU(2) interface variance

The tool looks for a **collective** counterexample to a buffered update inequality, not a physical energy measurement. A slow mixture can be missed even when every basis element passes. The output retains the minimizing coefficients in their named observable basis.

## Run an actual Wilson pilot

From the repository root:

```sh
python infinite_cube.py interface-variance capture --beta 2 --out coarse.json
python infinite_cube.py interface-variance capture --beta 2.2 \
  --shape 4 8 4 4 --block 4 4 4 4 --width 2 --spacing 1/2 --seed 38 \
  --out fine.json
python infinite_cube.py interface-variance ladder refinement coarse.json fine.json
```

This example matches **declared geometry only**. The couplings are illustrative, not scale-calibrated. At width one the marks are adjacent elementary plaquettes; widening both marks preserves their declared physical side and relative geometry. Add `--include-micro` at width greater than one to expose a microscopic residual separately, but do not transport that enlarged basis across incompatible spacings. For a volume comparison hold spacing, physical block and loop size fixed and increase compatible periodic extents. Inspection is not a continuum estimate.

### What is measured

The gauge-invariant feature list starts with the two normalized loop traces and their product. The reference update refreshes the union of the blocks that meet their support; update energy sums the refresh covariance of each of those boxes. Conditions are surrounded by the same finite periodic Wilson law. Boxes not meeting support contribute exactly zero. The default calculation averages over exterior configurations, not a uniform estimate for every pinned exterior.

For fixed exterior, the code measures half the outer product of differences from two separately initialized masked SU(2) heat-bath chains. At β=0 the inner draws are exact independent Haar. At β>0 link updates are heat bath, **the whole finite inner chain is not an exact block draw**. Outer and inner equilibration must be checked separately; no confidence bound is returned. More nested draws cannot repair an outer sampling bias. Use separate seeds, longer inner chains and independent repeats to assess sensitivity. The search uses a hot discovery chain and evaluates the frozen coefficients on a separate cold holdout. The ratio may exceed 1 because the numerator sums energies.

The measured residual is the reference-Gram-orthogonal complement of the initial linear-loop span **inside the registered basis**. The report retains the cross term: separate passes on the linear and residual pieces do not imply that mixtures pass. A null or unresolved near-null reference direction is not silently discarded.

## Exact and conditional checks

`interface-variance certify packet.json --eta 1/10` takes symmetric centers `G,D`, explicit nonnegative radii `G_error,D_error`, `rigorous: true`, and actual `error_provenance`. Supply exact rational values as JSON integers or strings such as `"3/10"`. An optional exact `witness` vector can be frozen ahead of time. With valid externally established enclosures the lower matrix can certify a finite-span pass, and a strictly positive-norm negative upper quadratic form can certify a refusal. Unresolved signs are inconclusive. A capture file is not an enclosure; altering its label cannot establish its error budget.

`interface-variance combine bounds.json --eta 1/10` takes externally established `coarse_lower`, `omitted_lower`, and `cross_upper`, plus `rigorous: true`, `error_provenance`, and `coverage_reference`. It checks the exact 2×2 comparison for a reference-orthogonal coarse/omitted split. This is an implication checker, not a generator of omitted-state or continuum bounds. Neither a finite-span success nor a sequence of finite empirical minima proves survival under refinement.

A synthetic regression (not Wilson) certifies that the coordinate tests pass while their sum fails:

```sh
python infinite_cube.py interface-variance certify examples/interface-collective-control.json
```


## Avoid nested warm-up when looking for one-sided bounds

```sh
python infinite_cube.py interface-variance stationary --beta 2 --horizons 1 4 12 \
  --frozen 1 1 -0.5
```

Condition on the same exterior and let P be a masked heat-bath sweep followed by its reverse. Each update layer is a conditional-expectation projection; the palindrome is a positive reversible contraction. **If the starting configuration has the equilibrium Wilson law**, it is already stationary under this conditional kernel. Half the difference Gram after k paired sweeps estimates ⟨F,(I−P^k)F⟩. In exact expectation these matrices are increasing and bounded above by the true full-refresh covariance. There is no inner warm-up to certify. A short trajectory still gives only a lower bound, not the full conditional variance.

An upper form is the second moment about any predictor measurable in the outside links. This command fits a regression from the discovery split using only visible marks and computes its error on a separate holdout. Apply both constructions to the reference update and each block, then sum the block forms. For a rigorous pass compare D lower against G upper. For a rigorous refusal compare D upper against G lower in a fixed positive-norm direction. The available output is empirical: the outer law and the error bars are not certified, and finite-sample matrix differences may disagree with their sign in expectation. Do not infer a violation from such a discrepancy.
