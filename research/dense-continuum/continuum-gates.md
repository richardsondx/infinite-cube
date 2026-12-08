# Independent Wilson continuum construction: gates and first test

**Status:** Conditional reduction and falsification controls, not a new construction, a mass-gap bound, or a resolution. Independent means reconstruct from the pinned Wilson probabilities without assuming the October existence theorem; use that theorem only as a cross-check. A scalar plaquette limit, a mass-inserted analog, an auxiliary simulation gap, and a different coupling trajectory are not substitutions.

## Target and public evidence

- [Jaffe–Witten, §4](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6) asks for a nontrivial quantum Yang–Mills theory on four-dimensional spacetime for every compact simple gauge group, with the specified axiomatic strength and a strictly positive, finite lowest excitation threshold. The definition forbids a vacuum-only “proof”; confinement and an isolated one-particle pole above the lower spectral threshold are not required. [Clay’s status page](https://www.claymath.org/millennium/yang-mills-the-maths-gap/) still lists the full problem as unsolved.
- [Yang–Mills working-group October assessment repository](https://github.com/yang-mills-group/YM) reports that the October submission constructs a Wightman theory from a four-dimensional Wilson scaling limit for every simple compact gauge group in the group’s assessment. It does not supply uniqueness of infinite-volume limits or a mass gap. [November verification](https://github.com/yang-mills-group/submissions/blob/main/reviews/openai-20261104/README.md) passes formal Existence and Matching targets, but the submitted perturbative reference itself still needs expert scientific identification. The result does not prove the hypotheses of the independent strategy below.
- [Osterwalder–Schrader I](https://doi.org/10.1007/BF01645738) and [II](https://doi.org/10.1007/BF01608978) must be read together. Use the 1975 reconstruction statement, including its test-domain and growth/analytic-continuation qualifications, or explicitly construct the Wightman boundary with all required properties; do not invoke “OS” on the basis of finite reflection positivity and smooth separated kernels alone.
- The **pinned Wilson task is stricter and more explicit than a slogan for Clay**: keep gauge-group conventions, the specified scale-setting/coupling and Wilson action, local label identifications and insertions, fixed-volume mesh limit followed by the specified volume subsequence, the relation of the mixed Euclidean hierarchy to the chosen phase, and the same witness for the positive-energy and gap clauses. Do not infer phase equality or interchange the limits. If exploring local deformations or adding an external mass in a control, label it a control, not the actual pinned law.

## A conditional diagonal-extension lemma

Let each countable field word \(w\) have a test space \(E_w\) (e.g. Schwartz tests for a full distributional hierarchy, or compact smooth tests supported in the open separated locus for the intermediate hierarchy). For Schwartz tests choose a countable rational dense linear set; for compact tests use an exhaustion by compacts and a countable dense linear set on each fixed compact with a slightly larger compact used to contain smooth approximants. Let \(L_{a,R,w}\) be the smeared Wilson correlation for that word, as a linear functional. The following are sufficient **for the stated convergence component**:

1. For each fixed physical volume \(R\), word and compact, find an \(a\)-independent finite constant/order giving \(|L_{a,R,w}(f)|\le C_{R,w,K}p_{m}(f)\). For Schwartz tests take a weighted Schwartz seminorm and no compact dependency. This is an estimate on the renormalized insertions, not on bare bounded link polynomials.
2. For the resulting fixed-volume limits \(L_{R,w}\), prove the same kind of envelope uniform in the outer volume subsequence on each word/domain. A stronger quantitative replacement is a two-parameter telescoping bound on adjacent refinements: \(|(L_{a_{j+1},R,w}-L_{a_j,R,w})(f)|\le \varepsilon_j(R,w,K)p_m(f)\) with \(\sum_j \varepsilon_j<\infty\); and separately a summable outer-volume increment bound on \(L_{R,w}\). Do **not** read fixed-volume summability as a uniform joint-limit estimate.
3. Preassign finite, countable data so all labels, linear constraints and mixed-word correlations use the same subsequences. For a group with a countable basis of fields, countably many words suffice; if the pinned target involves other label spaces, prove density and labeled continuity separately.

**Proof:** Uniform boundedness on each member of the dense linear set permits successive subsequence extraction and one diagonal over the countable union. For a test \(f\), approximate it by a fixed test \(g\) in that set in the seminorm of the envelope. For two regulators on the diagonal,
\[
|L_i(f)-L_j(f)|\le 2C p_m(f-g)+|L_i(g)-L_j(g)|.
\]
First fix \(g\), then send the regulators along the diagonal; this is the Cauchy criterion for every test. Taking the limit in the envelope makes the result continuous. Do the mesh extraction for each of the countably many prescribed volumes before the outer diagonal. Positivity of a finite reflected Gram matrix passes if every entry converges on its actual test, by taking limits of the scalar quadratic forms. Translation or rotation covariance only passes if lattice observables and their transformed tests have an error tending to zero for the relevant continuum symmetry; invariance under a fixed hypercubic group alone does not suffice.

This argument separates a potentially tractable problem (a cutoff-independent seminorm estimate) from the already elementary step (using it across infinitely many tests). It does not give a seminorm estimate, a full symmetry or contact extension, OS growth across arities, Wightman bounds, a phase-selection argument, or nontriviality. A diagonal also cannot manufacture positivity of approximants that were not reflection positive.

## Heureka: make the convergence failure local and executable

Use the following sequence, promoting each estimate separately. Frozen small controls may rule out a proposed criterion. Passing them never proves a uniform continuum estimate.

| Gate | First mathematically useful estimate | Adversarial first check |
|---|---|---|
| W0 Exact regulator | Write the precise Wilson expectation in a fixed physical box and match the scale prescription analytically, nonzero physical reference in the actual law. Freeze gauge group, insertions, smearing and normalization before testing. | Free/massive calibrations should not produce the same claimed scale when the wrong observable is intentionally substituted. |
| W1 Mesh compactness | At fixed \(R\), obtain a cutoff-independent bounded linear-functional envelope on one vacuum-subtracted scalar insertion, then mixed words with independent smearings on a countable dense set. Prefer certified dyadic increments with summable scales. | Feed \(L_j=j\ell\), or test only the kernel of \(\ell\), where \(\ell\) is a fixed nonzero continuous functional. The latter passes selected samples and fails the envelope on its missing direction. |
| W2 Collision control | Partition by minimal separation at physical scales \(2^{-k}\), and add clearly identified local terms when extending across diagonals. If two-point singularity obeys \(|K(z)|\le C|z|^{-s}\) in normal collision dimension \(c\), prove the Taylor-order shell estimate below. For multiple collisions build a nested/forest decomposition and prove compatibility on overlaps. | A shrinking approximate delta disappears in separated tests but survives as a contact term; growing coefficient can leave full smearing divergent. |
| W3 Symmetry + reflection | Prove transformed-lattice versus continuum correlation errors on a countable dense set of rotations and translations. Interpolate using the uniform envelope. Pass complete mixed reflection Gram forms by entry convergence, with allowed support preserved. | \(\sum_\mu p_\mu^4\) has exact hypercubic symmetry but is not rotation invariant; large positive diagonals do not prevent a negative eigenvalue of a mixed Hermitian matrix. |
| W4 Volume + phase | Repeat on an exhausting physical volume sequence with bounds uniform in volumes on a fixed support. Keep phase selection explicit and establish that the selected hierarchy has the claimed continuum Wilson origin. | Mixture of vacua with distinct means can keep a static connected term even when each component clusters. A selected phase may be gapped without uniqueness of the *mixture* or uniqueness across subsequences. |
| W5 Relativistic field + identity | Check one precise reconstruction theorem end-to-end, including arity growth or controlled boundary analyticity and identified local operator algebra. Preserve gauge-invariant operator relations, Ward/OPE and trace normalization if pinned. | Exactly zero fields satisfy many linear axioms; arbitrarily choosing Gaussian extensions may satisfy reconstruction while changing the target. |
| W6 Nontriviality | On the same witness construct one fixed centered local test with a lower bound on its **reflected** norm that survives both limits. Match the corresponding field labels and prove no exact subtraction annihilates this vector. | Fixed unnormalized pointwise UV signal, ordinary variance, finite-regulator noise, and a normalization chosen after looking can all be misleading. |
| W7 Gap, not existence | Separately prove a common physical-time lower spectral threshold on a dense physical space of this witness; show at least one nonvacuum excitation. | A decoupled soft sector does not affect correlations of probes on the other factor. |

### A local shell criterion, with real scope

For a single smooth collision submanifold, use local normal coordinate \(z\in\mathbb R^c\) and compact tangential supports. Subtract the Taylor jet of the test through degree \(r-1\) in \(z\) with a smooth cutoff near the origin. Suppose the regulator kernels have a uniform annular bound \(|K_i(z)|\le C|z|^{-s}\) on the shell \(2^{-k-1}\le |z|\le 2^{-k}\), and the regulator core below radius \(a_i\) contributes \(O(a_i^{c+r-s})\) on these Taylor-subtracted tests (not automatic; an \(O(a_i^{-s})\) pointwise core bound suffices for function kernels). Taylor bounds show the product integral is at most
\[
C' p_r(f),2^{-k(c+r-s)}.
\]
If \(c+r>s\), the shell series is summable. Given convergence away from the collision, this proves convergence on jet-zero tests: the outer finitely many shells converge and the common tail is small. On general tests there is still a finite collection of normal derivative-of-delta coefficients (possibly tangential distributions) to choose/control. If an approximate delta is given an arbitrary divergent coefficient for a lower jet, it proves why the jet bound does not settle those coefficients. Multiple collision strata are not covered by this single-submanifold proof. If an absolute bound fails, seek cancellations before concluding nonexistence; that failure refutes this sufficient bound, not the target.

Example: for the dimensional estimate \(s=8,c=4\) on a single two-point trace short-distance diagonal, choose \(r=5\) under a uniform \(|z|^{-8}\) bound; the Taylor remainder then yields a geometric tail. This does **not** derive the short-distance bound, determine lower jets, or treat the stress-tensor hierarchy. It converts a vague ultraviolet obstacle into two falsifiable, bounded obligations: an annulus envelope and contact normalizations.

## Next experiment/proof task

Start with a fixed regulated two-point gauge-invariant energy insertion. Use a prespecified family of separated smearings and phase/volume labels to compare adjacent meshes at fixed physical size, then collision-jet-zero smearings with orders \(r=4,5\). Use a shrinking-delta countercheck and report the exact normalizing factors, which shell bounds are interval-certified or merely sampled, the contribution from the core, and the untouched lower-jet and higher-word obligations. The acceptance threshold is analytic or rigorous interval control of the declared errors uniformly across the declared refinement family. Ordinary floating-point convergence of finitely many probes is a diagnostic only.

### Executed exact shell-model falsifier

Represent the cumulative mass of each four-dimensional annulus of a worst-case \(|z|^{-8}\) kernel by \(2^{4k}\) at radius \(2^{-k}\). This is a scalar positive radial shell surrogate, not a Wilson simulation. A Taylor-null order \(r\) gives cumulative contribution \(\sum_{k=1}^{J}2^{(4-r)k}\). Reproduced with Python exact rationals:

```python
from fractions import Fraction as F
def shell(J, r):
    return sum((F(2)**((4-r)*k) for k in range(1, J+1)), F())
for J in (4, 8, 16):
    assert shell(J, 4) == J
    assert shell(J, 5) == 1-F(2)**(-J)
    print(J, shell(J, 4), shell(J, 5))
```

Observed rows \((J,r=4,r=5)\): \((4,4,15/16)\), \((8,8,255/256)\), \((16,16,65535/65536)\). Every fixed annulus is stable in **both** cases, so perfect finite separated agreement does not certify a continuum distribution on arbitrary tests. At the borderline \(r=4\) the worst-case bound diverges; the actual logarithms or cancellations in Yang–Mills could improve it, and are not measured by this model. Conversely, an arbitrary contact term at the origin changes unrestricted tests but neither these jet-zero tests nor any separated test. That is a separate acceptance gate.
