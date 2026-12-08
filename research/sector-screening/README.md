# Twelve Wilson screening probes

**Result:** an actual pinned SU(2) Wilson link-color channel forgets in fixed physical time along the logarithmic weak-coupling trajectory. The estimate does not after removing neighboring trajectory pins by itself. Neither a proof nor a disproof of the weak-isotropic Wilson gap is obtained.

## Decision and branch rule

Use the [two-path bound](../block-screen/README.md#alternative-bound-only-separator-memory-that-reaches-the-future) rather than demanding full variance retention after revealing the separator. At a fixed initial exterior, write X for the source, Y for the future, W for separator history. Seek r<1 for within-separator memory and b<1 for memory transmitted via W, on the same physical cover. Where a branch fails, look for the smallest exact witness before moving to a weaker sufficient claim. The analytic branches ran in parallel; within each branch, later probes used the preceding result.

| Path | Probe | Result and branch taken |
|---|---|---|
| A: Wilson dynamics | A1. Does a trajectory still mix with arbitrary spatial tilts? | **Yes on one line with other trajectories pinned.** The projective diameter of each temporal kernel is at most 4β_t, unaffected by one-site tilts. Move to independent sets of lines. |
| A | A2. Does the mixing bound deteriorate with the number of pinned-color lines? | **No.** Three orientations times two transverse parities give six classes with at most one line per spatial plaquette. With other classes pinned, the channels factor and their maximal correlations take a maximum, not a product. Move to removing the pins. |
| A | A3. Does color-wise variance factorization remove the pins uniformly? | **Only in a controlled regime.** The whole-line color heat bath gives a volume-independent estimate if 12 tanh(|β_s| L_t)<1. This charges the whole time duration and fails as a sufficient criterion in weak isotropic scaling. Keep the dynamical bound and replace the static estimate. |
| B: transmission | B1. Can the actual transmitted correlation be isolated? | **Yes.** Sample the actual W once and take conditionally independent endpoints; the centered kernel is the integral of the product of the two centered conditional likelihood ratios. Bound this kernel, not each likelihood alone. |
| B | B2. Does imperfect single-probe transmission suffice? | **No.** Many independent noisy copies of a shared fair bit on both sides recover it by majority. Here r=0 but b tends to 1. Move to a direct operator bound for collective modes. |
| B | B3. Can one test only the terms connecting both sides? | **Yes, conditionally.** A uniform mixed log cross-ratio bound ε for the actual glued endpoint law gives b ≤ tanh(ε/4). Separate endpoint terms cancel. The reciprocal separator marginal matters; no uniform ε is shown in weak-isotropic Wilson. |
| C: red team | C1. Does a massive model have to pass worst-separator r<1? | **No.** For an equilibrium Gaussian evolution, retaining only the magnitude of the midpoint hides its sign. At a very large magnitude, both endpoints read the hidden sign almost perfectly; essential-supremum r=1 despite a positive mass. Try an averaged residual form. |
| C | C2. Does b=1 in a fixed initial exterior disprove a gap? | **No.** A six-state lazy reversible chain has nonvacuum transfer norm below 3/4 while a depth-2 initial exterior temporarily preserves a sign perfectly across a true intermediate observation. Try lifting the witness into the unconditioned norm. |
| C | C3. When does a conditional witness become a physical one? | **Only with a variance lift for this construction.** For initial event A and a future-only probe g, a normalized conditional witness contributes its conditional correlation times sqrt(P(A) Var(g given A)/Var(g)). In the six-state control the best future continuation of the localized sign still has squared norm tending to 1/16. Reject conditional soft witnesses without this lift and the selected continuum identification. |
| D: independent checks and executable referee | D1. Is the two-path coefficient merely an artifact of the proof? | **No in general.** Fair W, endpoints individually agree with W with probability 3/4; conditional endpoint joint law is half copied and half independent. Exact (r,b,ρ)=(1/2,1/4,5/8), attaining the proposed bound. |
| D | D2. Can averaging repair the massive-model failure from C1? | **Yes for that control.** For an equilibrium Gaussian process let q be its one-half-lag correlation. Even source probes have no conditional covariance with the endpoint after absolute midpoint is known. For odd probes, further revealing the sign dominates the predictor; the ordinary endpoint-to-midpoint Gaussian norm is q. Thus the averaged residual bound has r≤q, though worst-history r=1. This motivates testing the averaged form without discarding rare histories. |
| D | D3. Does the pinned-line bound really survive the physical scaling, not just a fixed lattice? | **Yes for the stated SU(2) coefficient.** With normalized fundamental trace the Lie-algebra basis of imaginary unit quaternions has adjoint Casimir 8, giving β_t/log(1/a)→11/(3π²)<2/5<1/2 on the assessed trajectory. At fixed τ and n=τ/a (integer for simplicity), the pinned-color bound is eventually ≤exp(−τ a^(−1/5)). It does not imply either a bound on the unpinned tube or identification across time boundary conditions. |

## Details of the Wilson rung

In temporal gauge with distant time-wall representatives pinned, a single link trajectory conditional on other trajectories has interactions exp(β_t q·q′), q on the quaternion unit sphere, multiplied by arbitrary positive one-site weights. Normalizing a row or multiplying a column does not change the mixed log cross-ratio. Its oscillation is at most 4β_t, giving conditional total-variation coefficient at most tanh(β_t) in both directions. Products along n time steps and an application of the spectral theorem to the forward/backward round trip give the L² bound tanh(β_t)^n. Independent channels tensorize by the largest centered norm. These are bounds for the pinned **Wilson** law, not Gaussian approximations.

With L_t spatial interaction time slices in a tube, the conditional influence between whole neighboring lines is at most tanh(|β_s| L_t) per shared plaquette incidence. There are at most twelve incidences per line. Parallel color heat-bath coupling when α=12 tanh(|β_s| L_t)<1 gives a spectral gap at least 1−α for the sum of the six color conditional variance forms. Combining the single-color transfer estimates and the conditional variance identity gives the squared unpinned within-separator bound
`r² ≤ 1 − (1 − α)(1 − tanh(β_t)^(2n))/6`.
This controlled bound is uniform in the number of lines, not in isotropic refinement. Pinning time-wall representatives is material to the finite factorization; a proof on the prescribed periodic Wilson correlation family still needs a matching argument.

The [independent assessment, sections 3–5](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf) is used for the trace convention and coupling trajectory, not for a mass-gap theorem.

## What the verifier can and cannot decide

Run `python infinite_cube.py block-screen --transmitted-control`. Supply an
exact JSON manifest of kind `exact-transmitted-joint-law` with atoms
`[X,I,W,Y,probability]` and rational unsquared caps
`within_separator_rho` and `transmitted_rho` to check your own finite law.
The verifier checks the worst-separator and averaged forms separately, reproduces
the sharp 5/8 control, and separately checks the direct finite-law bound.
A trivial correlation cap of 1 is explicitly not strict screening.


For any source f, the weaker averaged residual condition is
`E Var(f | I,W,Y) ≥ (1−r²) E Var(f | I,W)` on every direction, at fixed I.
Conditional Cauchy–Schwarz and total covariance then give the same two-path bound with b. Requiring this inequality separately for every W is sufficient, but not necessary. Conversely a failed within-separator test is not itself evidence for a physical slow mode: taking independent bits X,Y and W=X XOR Y gives r=1, b=0 and actual ρ=0.

For actual Wilson blocks the next tractable targets are the **averaged residual Gram form after removing the trajectory pins** and the **connected part of the correctly normalized glued separator law**. Each must have a constant uniform in the regulators on the intended cover. Even success there needs slice variance factorization, matching to the renormalized periodic correlation family, and a common rate on the dense physical family in the selected continuum theory. [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
