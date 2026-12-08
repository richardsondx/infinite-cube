# Collective square study

`collective-study` measures the three spatial orientations of a gauge-invariant
Wilson square at **every spatial anchor**, resolves spatial momentum, and
reports their full complex connected correlation matrices. The earlier
`physical-loop-study` is complementary: it accepts arbitrary named rectangle
families and products at fixed physical locations but does not scan momenta.

```sh
python infinite_cube.py collective-study --regression
python infinite_cube.py collective-study --tau 1/2 --ledger-depth 1 \
  --momentum 0 0 0 --momentum 1 0 0 --momentum -2 0 0 \
  --out local-results/collective.json
```

`--loop-width`, `--spacing`, `--spacing-temporal` and `--tau` use exact
physical coordinates (fractions such as `1/2` are accepted). A loop must
fit before winding; temporal lags must fit within half the periodic time
extent. The same physical width can be used on different meshes. Match
the reported physical momentum, not the integer bin alone, if a box
extent changes. Directional couplings are allowed, but a sequence of
bare parameters does not establish a line of constant physics.
For SU(2), `--sampler heatbath` uses the local Wilson conditional instead
of Metropolis proposals. See the [independent restart ladder](../collective-ladder/)
for comparisons and why a better sampler is not a mixing certificate.

## Measurement and guardrails

FFT axes are spatial, use unitary normalization, and carry the geometric
square-center phase for every orientation. Cross-chain products remove
the ensemble mean, not the volume mean in each configuration; the latter
would erase all zero momentum. Only the first half of the chains chooses
the largest generalized training quotient across the requested modes.
The second half grades that frozen momentum and coefficient vector. On
cubic boxes at zero momentum, scalar and traceless orientation results are
also shown. No full-cubic labels are assumed at nonzero momentum.
The full matrices, reference rank, and negative directions are retained.

The holdout uses a whole-chain jackknife sensitivity range, not a
coverage guarantee. It **withholds a directional verdict** if the mean
difference between hot and cold initializations exceeds half the
reference RMS for that direction. That threshold is a heuristic warning:
agreement is not proof of equilibrium. `--ledger-depth` adds empirical
second differences C_k−2C_(k+1)+C_(k+2), a diagnostic for time-independent
offsets; it preserves negative estimates and cannot certify selected
vacuum moments.

Two finite periodic checks (the command above, and `--chains 16 --sweeps 56
--burn 36 --thin 2 --seed 4047`) both selected zero momentum. Raw held-out
quotients were approximately .985 and .932. Both were marked **ungraded**
because hot/cold initialization shifts were large. The first also had a
negative filtered moment. These are not estimates of a physical gap or
evidence for gaplessness.

## Six Handover/Heureka probes and what changed

| Probe | Result | Instrument decision |
|---|---|---|
| 1. Proof anchor and omitted spins | Local perturbation theory is relevant near the electric anchor ([Yarotsky](https://arxiv.org/abs/math-ph/0412040)), not the weak-isotropic trajectory. At the solvable Wilson anchor a fixed spin cutoff on shallow blocks can miss a transfer eigenvalue tending to one. | Regression gives a rigorous lower bound from one omitted plaquette spin; main tool cannot certify an all-spin remainder. |
| 2. Disproof test | Even in gapless free Maxwell, enlarging spatial support at a fixed time-smearing scale can leave a nonzero normalized stress excitation ratio. Joint spacetime scaling or physical time filtering is needed to see the low-energy band. See the [stress spectral decomposition](https://arxiv.org/abs/2012.08538). | **Not yet automated:** matched spacetime stress probes and a verified continuum-state bridge. |
| 3. Representation | Exact controls give diagonal quotients 1/2 and a collective quotient 9/10. A translation-invariant model has different quotients at zero and Nyquist momentum even though the local quotient is 1/2. | **Shipped:** full momentum-resolved complex Gram matrices, rank and a frozen directional audit. |
| 4. Fourier proof audit | At the electric anchor the unsigned edge–face map drops rank on Nyquist planes. Its Hessian has distinct near-zero directions at other momenta as the grid grows. Finite injectivity or matching Taylor jets does not certify a uniform interacting bound. | **Shipped:** exact-fraction electric curvature controls at zero and two Nyquist cases. **Not yet automated:** an interacting uniform remainder on actual weak-isotropic grids. |
| 5. Lean/ledger bridge | Arithmetic reproduced independently. A Lean proof would still need the same selected continuum witness and lower-band exclusion on a total word family. No new theorem was compiled. | Keep measured reports separate from conditional rational spectral certificates. |
| 6. End-to-end instrument | Real Wilson pilots identified a slow-looking collective direction and refused to grade it under obvious initialization sensitivity. | **Shipped:** holdout, start-split diagnostic, and optional phase-filtered moment output. This is a finite diagnostic, not a proof or disproof. |

For the omitted-spin control, at zero spatial coupling the first omitted
spin above j=1/2 inserted around one contractible square is a physical
gauge-invariant transfer eigenvector. At two time steps its multiplier is
[I_3(beta_t)/I_1(beta_t)]^8, enclosed using positive Bessel series and rational
remainder bounds. It lower bounds the operator norm of the discarded
sector: roughly .01476, .36230, .77804 at beta_t=8,32,128. This is
not an upper bound and two lattice steps are not a fixed physical time.
It is a regression against treating a fixed representation truncation
as automatically safe at shallow refinement depth.

**Next proof-facing upgrade:** a selected-vacuum error certificate, a
genuinely matched spacetime width/lag family for the stress probe, and a
rigorous remainder controlling omitted directions at a fixed physical
blocking scale. Passing an empirical conservation or contraction test
cannot substitute for these.
