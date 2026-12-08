# Pin release: twelve adaptive probes

**Result.** Microscopic trajectory pinning can fail even with a true physical gap. We verified a replacement for the massive free-field control: release overlapping spatial blocks of fixed physical size as whole trajectories. For SU(2) Wilson there is a stronger anisotropic moving-window bound, but no uniform pin-release or separator transmission theorem at weak isotropy.

## The decision

The previous Wilson result fixed all neighboring spatial-link histories, then proved rapid temporal forgetting in the retained link color. That controls the variance *still present after seeing all the neighbors*. The proposed next step was to prove that this fraction stays positive with finer grids. The tests below ask when that premise is true, when it can fail, and which alternative conditions suffice. The branches ran in parallel; within each branch the result determined the next test.

| Branch | Probe | Decision and evidence |
|---|---|---|
| A: Wilson | A1. Can one avoid pinning the full time slab? | **Yes in a controlled regime.** Update each color in sliding time windows of length $h$, not as whole trajectories. Temporal influence is limited to the window edges. This gives a bound independent of the full slab duration, so test the transverse interaction term next. |
| A | A2. Can worst-case single-time transverse influence stay small at isotropy? | **No for this conditioning.** In SU(2), five unit staples can sum to zero; flipping the sixth from plus to minus yields conditional Haar tilts $e^{\pm\beta q_0}$. The two conditional laws become disjoint in the limit in total variation. This rules out a uniformly small microscopic worst-pin coefficient, not averaged Wilson screening. |
| A | A3. Can weighted coupling of windows screen a whole physical tube? | **Yes in the controlled anisotropic regime.** Weight disagreements by temporal distance; the boundary influence across $n$ steps decays geometrically in $n/h$. Window length alone still cannot repair the transverse term at weak isotropy. |
| B: separator | B1. Does center symmetry eliminate all potentially troublesome sectors after exterior links are fixed? | **No.** On a periodic spatial slice, the inactive exterior can contain winding loops. A one-form center twist changes the corresponding holonomy trace and cannot be undone by a gauge transformation fixing those links. Move to an invariant estimate that does not discard sectors by symmetry. |
| B | B2. Must each step of the separator path forget on its own? | **No.** For a centered future probe, the total squared-norm loss is the sum of two nonnegative conditional variances. It suffices for their sum to be uniformly positive relative to the original norm. Move to a test of both losses with a single reversible chain. |
| B | B3. Can one test the collective memory as a relative escape probability? | **Yes, conditionally.** The posterior round trip $Y\to W\to X\to W'\to Y'$ has centered norm $b^2$. Conductance gives an upper bound, and a near-invariant cut gives a lower bound. A rare cut alone says nothing. No uniform Wilson conductance or vanishing-exit cut is known here. |
| C: adversarial | C1. Can equal-time statistics determine the fate of a dynamical bound? | **No.** Two local quadratic Gaussian Hamiltonians can have identical equal-time covariances but different low-momentum oscillator rates, one gapped and one gapless. Test whether pinning fails even when the true gap stays fixed. |
| C | C2. Does entire-history conditioning fail with only two colors and an independent midpoint law? | **Yes.** Independent Gaussian modes of rates $m,M$ rotated into two colors have an independent midpoint and gap $m$. As $M/m$ grows, the other color's full history leaves only $2\sqrt{mM}/(m+M)$ of a unit variance, whereas a fixed number of snapshots need not erase it. Check whether the effect requires Gaussian variables. |
| C | C3. Does the loss survive a finite non-Gaussian control? | **Yes.** In a reversible four-state chain, one bit flips at a fixed rate; the activity of the other bit reveals the first bit more and more accurately without closing the chain's gap. The failure is information in the trajectory, not an artifact of infinite-dimensional Gaussian regression. |
| D: physical geometry | D1. Does the microscopic failure occur in a local relativistic free lattice regulator? | **Yes.** The spatial constant mode has mass $m$, but microscopic pinning gives each unpinned line an effective mass $\sqrt{m^2+6/a^2}$. The summed retained fraction goes to zero linearly in mesh spacing $a$, even as the physical transfer gap tends to $m$. Reproduce with the script below. |
| D | D2. Does releasing overlapping entire physical blocks fix retention in this same model? | **Yes for Gaussian fields.** A spatial partition of unity controls the spacetime precision form with a constant depending on the mass and physical padding, not the mesh. Gaussian conditioning lifts the inequality to all square-integrable midpoint probes. Then check the conditional time transfer for the same blocks. |
| D | D3. Do those released blocks also forget in physical time? | **Yes for the same Gaussian law.** The conditional centered Hessian in each block has the spatial Dirichlet mass floor. Pin values shift conditional means but not covariances. The same physical cover therefore passes both tests in the control; neither step has yet been transferred to interacting weak-isotropic Wilson. |

## Reproduce the microscopic failure

Run `python research/pin-release/check.py`. Let $A=m^2-\Delta_{a,4}$ be the isotropic massive Gaussian precision, on a spatial torus and an infinite Euclidean time lattice. The midpoint spatial constant mode has variance
$V(m)=1/[m\sqrt{m^2+4/a^2}]$, from the one-dimensional time Fourier integral. Condition on all trajectories outside one spatial checkerboard color. Each remaining site is isolated spatially, with temporal precision corresponding to $M^2=m^2+6/a^2$. If the observable is the normalized sum over all spatial sites, one color contributes its volume fraction times $V(M)$; summing over both colors gives
$$
\frac{V(M)}{V(m)}=\frac{m\sqrt{m^2+4/a^2}}{M\sqrt{M^2+4/a^2}}
\sim \frac{ma}{\sqrt{15}}.
$$
The actual physical transfer gap is $2\operatorname{arsinh}(am/2)/a\to m$. Thus no strengthening of the microscopic temporal mixing estimate can supply the missing retention for this control.

## Why fixed physical padding fixes both free-field checks

Let $\chi_c$ be spatial partition functions for a fixed number of padded block colors, time independent, nonnegative, and summing to one. Take each same-color support as a disjoint union of separated blocks. At fixed overlap there is $C_\chi$ independent of the regulators with $\sup_x\sum_{c,j}|\nabla_{a,j}\chi_c(x)|^2\le C_\chi$. The discrete product rule and $A\ge m^2$ give
$$
\sum_c\|\chi_c u\|_A^2\le (2+2C_\chi/m^2)\|u\|_A^2 .
$$
Here $\sum_c\chi_c^2\le1$, the temporal gradients create no cutoff term, and each $\chi_c u$ is supported on the released block trajectories. By duality the full variance of any linear source is bounded by this constant times the sum of its conditional variances. In Gaussian (L^2), conditional expectation is the direct sum of tensor powers of the first-chaos projection. The variance inequality lifts because (I-P^{\otimes n}\ge (I-P)\otimes I^{\otimes(n-1)}) for each projection. It applies to arbitrary midpoint probes. Conditional static covariance is that of the same Gaussian precision restricted to the block, with spatial Dirichlet boundary. Each eigenmode of the conditional spatial precision has squared mass at least $m^2$, giving temporal contraction at most $e^{-\tau (2/a)\operatorname{arsinh}(am/2)}$ at physical lag $\tau$. Frozen exterior linear Gaussian histories affect means, not this covariance. This is a spacetime trajectory result for the free control, not a Wilson covariance comparison.

## Controlled Wilson moving-window estimate

Use a finite temporal-gauge slab with representative endpoints pinned and conditional independence within each of the six link colors. Put $B=e^{2\beta_t}$. For intervals of $h$ time sites, the color heat-bath at rate $1/h$ per interval has Hamming-coupling influence
$$
\alpha=(B-1)/h+12B\tanh|\beta_s|.
$$
The first term comes from propagation of the two adjacent temporal boundary discrepancies: each decays geometrically at rate $\tanh\beta_t$. A single changed neighboring spatial link changes a single time-site tilt for every shared plaquette. Couple that time marginal, then both temporal directions, giving a factor at most $B$ per affected incidence and at most twelve incidences per link. If $\alpha<1$, this gives a static variance bound for moving-window updates. When $h\le n$ for the initial-to-future separation in lattice steps, every window touching the initial midpoint avoids the future wall. Only those windows contribute to a midpoint probe's variance; their total rate is at most six. The resulting conditional squared norm satisfies $r^2\le1-(1-\alpha)/6$. This requires no small interaction times **whole slab length**, but still requires $B\tanh|\beta_s|$ small. It does not cover weak isotropy.

A weighted version in a single finite tube puts weight $q^{t/h}$ on discrepancies at time $t$, with $q>1$ and $q\alpha<1$. The same coupling gains at most a factor $q$ when a discrepancy moves within a window. Comparing different initial pinned walls with common other pins gives a boundary source bounded by $S q\theta/(1-\theta)$ for $S$ spatial links and $\theta=\tanh\beta_t$. The equilibrium bound on future-wall row total variation is at most
$$
\frac{S q\theta}{(1-\theta)(1-q\alpha)}q^{-n/h}.
$$
Time reversal gives the corresponding reverse bound; round-trip contraction yields the same centered $L^2$ correlation cap, truncated at one. For a fixed physical tube, $h$ of order $e^{2\beta_t}$, and $\beta_t\le(1/2-\epsilon)\log(1/a)$, the factor $q^{-n/h}$ beats this polynomial prefactor if the controlled spatial term stays small. The spatial term, not the temporal propagation, blocks the isotropic application.

## The next actual Wilson test

Use blocks that retain their physical size as the lattice refines and avoid freezing microscopic trajectories inside them. On the same block geometry, target a lower bound on the sum
$\mathbb E\operatorname{Var}(f(Y)|W)+\mathbb E\operatorname{Var}(\mathbb E[f(Y)|W]|X)$
relative to $\operatorname{Var} f(Y)$. This is exactly the squared-norm loss of the separator path. For the positive reversible posterior round trip, a uniform lower bound on conductance suffices by the [reversible Cheeger bound](https://www.ams.org/journals/tran/1988-309-02/S0002-9947-1988-0930082-9/); a cut with small exit probability **relative to its mass** tests the opposite direction. Neither result is established for the Wilson conditional law at weak isotropy, and even that conclusion would still need matching to the specified continuum theory.
