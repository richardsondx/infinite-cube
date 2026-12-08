# Using the spectral ledger as a proof gate

**Status:** Exact phase-transfer and refinement criteria, a solvable Wilson
calibration, and an open weak-isotropic comparison. Neither verdict is established.

## The ledger can use mixed continuum correlations, conditionally

Suppose the lattice limit is a mixture of identified OS-reconstructed
phases with common physical word labels. In each phase xi, at one fixed
physical duration tau let T_xi be its positive transfer. For any word j,
let Cbar_j(k) be its *mixed* correlation at k*tau. For fixed deterministic
positive weights alpha_j with sum_j alpha_j Cbar_j(0)<infty, form

    m_k = sum_j alpha_j [Cbar_j(k) - 2 Cbar_j(k+1) + Cbar_j(k+2)].

If the stated disintegration identifies these correlations, the bracket
is the integral of phasewise expectations of (I-T_xi)^2 T_xi^k.
This is nonnegative. The two differences cancel the phase-dependent static
vacuum term automatically. For z0>1, Tonelli gives exact equality between
sum_k z0^k m_k and the phase average of the corresponding nonnegative
series. A finite mixed bound therefore gives the same spectral exclusion
below log(z0)/tau in **almost every** phase whose labelled states are total.
If the mixed field has a positive filtered moment, a nontrivial gapped
phase then exists. This avoids proving the rate separately for a
hand-selected phase; it does not prove the required disintegration,
cyclicity, nontriviality, or the uniform Wilson bound. The exact control
uses two gapped phases with opposite means; their unfiltered mixed
correlation tends to nine, while the filtered series has finite value
19/20 at z0=3/2.

Continuum construction is a separate audit. The
[November 10 Yang–Mills group validation](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf)
reports a Wightman construction from a Wilson scaling limit and a selected
phase trace normalization, but does not establish a mass gap or uniqueness.
Rather than assume a new independent construction, match the ledger's
word labels and inner products to the actual selected-phase construction.
First check: import one centered stress-trace field with its native
nonzero statement and prove that it gives a nonzero vector in the same
physical Hilbert space. Keep label matching, the trace excitation, and
totality as distinct checks. The inspected native construction retains
`Headline.TraceExclusions F` on its own witness. Its `hierarchy` uses
`toLabel := S.pin` and `centeredTrace := TraceExtension.center F`, while
`TraceExtension.pinned F` is definitionally this same label. Thus the
source-level port is to change the desired nonzero-label goal to
`TraceExtension.pinned F ≠ 0` and apply
`TraceExtension.nonzero_strength F trace.positive trace.shortDistance`.
This port was identified by source inspection, not recompiled here.
Do not infer it from the weaker exported separated-point trace fields
alone. For Clay one still needs the result for each
compact simple gauge group.

## One-step transfer criterion and its falsifiers

Work on the excited sector at a fixed physical time tau. Let D_c=I-T_c
satisfy D_c >= delta_c I. For the fine defect D_f write its block matrix
[[A,B],[B*,C]], in the image of an isometric coarse injection and its
orthogonal complement. Sufficient conditional inputs:

1. A >= (1-epsilon) D_c under the identification.
2. C >= 2 delta_c I.
3. B C^(-1) B* <= eta A, where eta<1/2.

For delta=(1-epsilon)(1-2eta)delta_c, one has
C-delta I>=C/2, so the complement Schur term is at most 2eta A.
The Schur complement of D_f-delta I is therefore nonnegative.
A summable, sufficiently small cumulative loss leaves a positive
physical-time margin across refinements. For example the product of
factors is at least 1-sum(epsilon_j+2eta_j) if this sum is <1.
A mere limit epsilon_j,eta_j ->0 is insufficient, and lower bounds
on two diagonal blocks alone do not control their mixed vectors.
The included exact checker exercises both failures. This is a sufficient
criterion on a common Hilbert space; it may be too strong on all
cutoff states, and it does not itself justify continuum identification.

**Exact Wilson calibration, not the weak-isotropic theory.** With spatial
coupling zero in temporal gauge, the link transitions are independent
central convolutions and the vacuum is Haar. Along disjoint paths of b
fine links, multiplying the links gives the exact coarse transition
with b-fold convolution; composing b_t time steps multiplies the
exponent by b_t. Its dimension-n character coefficient is
[I_n(beta)/I_1(beta)]^(b*b_t). For more than one convolution this is
not another one-parameter Wilson kernel at any finite beta': the
large-n coefficient has log asymptotic -(b*b_t)n log n+O(n), versus
-n log n+O(n) for any single such kernel. A refinement that retunes
just beta has therefore already thrown away spectral information even
at the exactly solvable anchor. The cocycle follows from conjugation invariance of the
increments. There is no residual memory at this calibration. A
contractible loop of perimeter p links has fundamental multiplier r^p
for a fixed physical time (r now includes the chosen number of time steps).

But tuning the very same physical square to transfer 1/2 on every
refinement requires r^(4*2^j)=1/2. On that fine lattice a one-plaquette
state has energy log(2)/2^j at tau=1, which tends to zero. An interior
fine plaquette using an edge outside the coarse paths is orthogonal to
all lifted coarse observables by Haar integration on that edge. Thus
*exact preservation on lifted probes can coexist with failure of a
complement bound*. This probe shrinks in physical size, and spatial
coupling is zero, so it is **not** a continuum counterexample or a
statement about the actual weak-isotropic trajectory.

At nonzero spatial coupling, the disjoint-path convolution no longer
proves independence. The first graded Wilson test is to quantify the
memory left after one fixed-physical-size gauge-invariant block, compare
coarse Gram forms including off-diagonal terms, and bound the complement
or prove those directions consistently disappear from the selected
continuum. An eventual positive ledger bound needs a depth-uniform
budget, not comparisons for finitely many times only.

A specific response measure is available: write D(F) as a positive
squared difference across one slab and G(F) as a squared difference
between independent draws with the same endpoint marginal. Along a
finite Wilson interpolation with weight exp(-u(V+V')) on two replicas,
the derivative of log(D/G) is the expectation of V+V' under the
G-biased law minus its expectation under the D-biased law, wherever
both positive. Normalizing factors cancel. Integrably summable bounds
on that *difference* across scales would preserve the defect ratio.
Bounding V by its total action oscillation costs volume and does not
grade. The next discrimination is locality of this response in actual
weak isotropic Wilson slabs, not agreement of one refitted bare beta.

## What a disproof probe would need

One candidate, conditional on an identified conserved symmetric stress
tensor, uses twice the conservation law: on smooth vector-valued smeared
states H^2 T_00(f)Omega equals, up to conventions, the sum of spatial
T_ij(partial_i partial_j f)Omega. For an actual smooth-vector domain and
the same centered continuum smears, a gap Delta implies that the norm of
the latter sum is at least Delta^2 times the original centered energy-density state
norm. A sequence of nonzero normalized states for which that ratio tends
to zero would be a genuine gaplessness witness in that construction.
A raw Ward identity at separated points is not a replacement for this
operator-state identity. No such Wilson sequence is demonstrated here.
Disproving the Clay existential claim additionally requires ruling out
admissible gapped alternatives for some group.

```sh
python research/ledger-refinement/check.py
```
