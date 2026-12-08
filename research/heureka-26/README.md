# 26 Heureka investigations and 12 adaptive decisions

**Verdict:** no proof or disproof. Six reusable agents received 26 distinct investigations in waves, with one integrated ledger. The new actual Wilson result is a **coupling-averaged** bound on equal-time spatial plaquette susceptibility; the obstruction to extracting the required pointwise isotropic bound is now explicit. No covariance spike is asserted in actual Wilson.

## Twelve adaptive decisions

| # | Question tested | Decision and next branch |
|---|---|---|
| 1 | Does positive Wilson transfer give an upper bound on the full zero-momentum equal-time variance? | **Yes, under an average in coupling.** The spatial pressure Hessian dominates the per-slice variance. Try converting the average into the required isotropic bound. |
| 2 | Can the average alone certify the specified isotropic coupling? | **No.** A positive two-state transfer has negligible integrated curvature but a large spike and a closing physical gap at the exact target. Ask for a uniform modulus, not extrapolation. |
| 3 | Does the finite Wilson derivative bound supply that modulus? | **No.** The exact third-cumulant bound scales with the volume and only controls a shrinking window. Try exact isotropic symmetry instead. |
| 4 | Does isotropic pressure measure the spatial susceptibility by rotation symmetry? | **No.** The six-plane Hessian contains an anisotropy sector invisible to scalar isotropic curvature. Move to inhomogeneous, oriented sources. |
| 5 | Can published Wilson weak-coupling bounds control that spatial real-trace source? | **Not in the sources checked.** The uniform imaginary-trace moment bound has a vanishing defining SU(2) observable, and position-uniform moments do not give summability. Keep a real, matched probe. |
| 6 | Can one reconstruct the quantity from a single-copy moment bound? | **No.** A two-copy conditional source difference isolates precisely the part of the variance that passes to the future. An exact finite-source remainder gives a checkable threshold. |
| 7 | Can local Gibbs-update currents prove that physical-time contraction directly? | **Not by telescoping.** One-link update laws are singular with respect to matched-time Wilson endpoint laws. Smoothing by a shared endpoint is sufficient only if its overlap and congestion are controlled. |
| 8 | Can pure gauge rotations make that smoothing cheap and still move a neutral source? | **No.** They leave the trace unchanged. Physical link rotations can move it but need a relative budget and a proven endpoint-current identity. |
| 9 | Does coarse gauge-invariant blocking preserve the surviving source? | **No in general.** Straight skeleton blocking erases unit-norm electric-anchor plaquette packets even after physical-time filtering. An owned-halo cover records them in the Haar control; check relative physical Gram at interacting coupling. |
| 10 | Can small diagonal bounds at every scale settle the full matrix? | **No.** An exact positive transfer tower has diagonal caps of 1/2 and true spectral edge 1. Control cross-scale returns and norm transport, not merely individual scale labels. |
| 11 | Can periodic or local purity data stand in for selected vacuum dynamics? | **Only with additional matching.** Thermal dilution and environment-controlled local evolution each give exact counterexamples; a product case shows the correct local-dynamics criterion can avoid global purity. |
| 12 | Did any route prove or refute the stated mass gap? | **No.** No common exact decay rate on the full selected dense family or surviving low-energy band sequence. Prioritize a small matched real-trace source Hessian and explicit covariance norms, not more nearby-coupling fits. |

## The actual Wilson estimate and why it stops

Let $S_t$ be the sum of normalized fundamental traces of all spatial plaquettes at time $t$. At fixed temporal coupling and finite periodic regulator, let $p$ be log partition function per spacetime site. Differentiating the spatial coupling gives $p''=V^{-1}\sum_j\operatorname{Cov}(S_0,S_j)$, where $V$ is the number of spatial sites. Every summand is nonnegative: in the positive transfer spectral decomposition the off-diagonal entries are nonnegative squares with positive weights, and the diagonal part is a thermal variance. Therefore
$$
V^{-1}\operatorname{Var}(S_0)\le \partial_s^2p(s),\qquad
\int_B^{2B}V^{-1}\operatorname{Var}_{s}(S_0)\,ds\le \partial_sp(2B)-\partial_sp(B).
$$
The elementary near-identity Haar restriction for the deficit action bounds $-\log Z$ per site by $O(\log B)$ for comparable couplings. Convexity bounds the nonnegative spatial deficit expectation at $B$ by the pressure secant from $B/2$ to $B$, hence by $O(\log B/B)$. The displayed upper bound is thus $O(\log B/B)$ and the **interval average** is $O(\log B/B^2)$ uniformly in the periodic volumes. At fixed spatial regulator Fatou carries the coupling average to its transfer vacuum if those equal-time correlations converge pointwise as the time period grows. It does not select the prescribed isotropic point. No tree-gauge improvement is needed for this estimate; no sharper entropy asymptotic is relied on here.

Even on an exactly symmetric isotropic four-torus, hypercubic symmetry distinguishes the scalar coupling direction from an anisotropy direction. If the six-plane Hessian has a diagonal entry $a_0$, shared-axis entry $b_0$, and disjoint-plane entry $c_0$, its scalar eigenvalue is $\lambda_0=a_0+4b_0+c_0$ and complementary-antisymmetric eigenvalue is $\lambda_3=a_0-c_0$. The isotropic directional curvature is $6\lambda_0$; the direction varying only spatial planes has curvature $3(\lambda_0+\lambda_3)/2$. Positive semidefiniteness alone does not bound $\lambda_3$ by $\lambda_0$.

The explicit countercontrol uses $K(x)=\begin{pmatrix}e^{Ncx}&\delta\\\delta&e^{-Ncx}\end{pmatrix}$ with positive entries and determinant $1-\delta^2>0$. For $p=N^{-1}\log\lambda_+(K)$, $|p'|\le c$ and $p''(0)=Nc^2/\delta$. With $N=a^{-3}, c=a, \delta=a^2$, the integrated curvature is at most $2a$, the height is $a^{-3}$, and the physical gap at equality is $2\operatorname{artanh}(a^2)/a\to0$. This is a strictly positive Gibbs transfer counterexample to interpolation from averages, not an observed Wilson effect. Run `python research/heureka-26/check.py`.

## Next proof-grade certificate

For a real centered bounded probe $F$ on the actual matched endpoint law, draw two futures independently conditional on the same source $X$. Define
$$
K_F(t)=\log\mathbb E e^{t(F(Y_1)+F(Y_2))}-2\log\mathbb E e^{tF(Y)}.
$$
Then $K_F''(0)/2=\operatorname{Var}(\mathbb E[F(Y)|X])$. In a reversible stationary transfer law this is the squared norm of the transferred vector. A genuinely uniform relative bound $K_F''(0)/2\le\theta\operatorname{Var}F$, $\theta<1$, would certify fixed-physical contraction for that probe. To certify a full sector, all combinations must satisfy a common margin with correct reflected norms. For bounded $|F|\le M$, the absolute error of $K_F(t)/t^2$ as an estimate of the curvature coefficient is at most $(40/3)M^3|t|$, by the tilted third-moment bound. One-copy moment envelopes, using a nonzero $t$ without the remainder, or replacing the actual separator-normalized two-copy law do not suffice.

The first actual target is a matched smeared real trace with nonzero norm, on the right periodic/vacuum path. The all-probe matrix, pure phase, conserved sectors and other compact simple groups remain distinct. [Official Clay problem](https://www.claymath.org/millennium/yang-mills-the-maths-gap/).

## Integrated 26-job ledger

The rows record evidence and scale ceilings rather than count a conditional lemma or toy control as a Wilson proof.

| Job | Strategy | Result / limit |
|---|---|---|
| 01 | Pressure susceptibility | Same-observable positivity bounds the equal-time variance by the spatial Hessian. Coupling average only. |
| 02 | Inverse Dirichlet moment | Relative resolvent control yields fixed-physical contraction for a packet; uniform evolved-packet control would iterate. No Wilson current. |
| 03 | Spatial covariance countercontrol | Massive free field normalized to unit site variance can have a divergent fixed-physical-smeared variance relative to the microscopic coefficient norm. |
| 04 | Actual weak-coupling literature | The closest [moment theorem](https://repositorio.usp.br/directbitstream/ef6d3c36-bb3e-4609-acf3-305a632492f3/3265110.pdf#page=45) tests imaginary trace, trivial in defining SU(2); [anisotropic real-trace theorem](https://arxiv.org/html/2611.39042v1) does not cover isotropy. |
| 05 | Selected-sector quantifiers | Certified packets and their time spans exclude low spectrum only in their closed sector; an independent hidden tensor factor leaves all trace data unchanged. |
| 06 | Scale innovations | Nested actual pushforward conditional expectations give exact orthogonal innovations; off-diagonal transfer blocks consume margin. |
| 07 | Move coupling slightly | Nearby-coupling averages can survive fixed-spatial-volume vacuum limits by Fatou; neither bare ratio tending to one nor a coupling-by-coupling selection identifies the exact trajectory. |
| 08 | Lift a local current | Single-link currents are singular in the matched-time joint law. Two-leg routing from common endpoint overlap is conditional on overlap and congestion. |
| 09 | Pin-resistant gapped adversary | A bounded translated readout with independent site noise retains a fixed local variance under trajectory pins yet shares a collective fluctuation across a physical box. |
| 10 | Constructed contacts | The [assessment](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf) separates reconstructed Wightman distributions from lattice convergence across Euclidean collisions. A logarithmic trace singularity improves continuum test integrability, not lattice-core control. |
| 11 | Thermal dilution | Many thermally populated levels hide a soft mode visible to the same vacuum probe. Positivity only helps with a vacuum-weight or local domination bound. |
| 12 | Fixed-time multiscale leakage | Energy-cut projections give conditional cross-scale estimates; an exact matrix tower shows diagonal scale data do not suffice. |
| 13 | Rotate midpoint links | True gauge rotations leave neutral observables unchanged. Non-gauge rotations pay a KL cost; explicit single-link tilt KL does not establish endpoint divergence. |
| 14 | Exact electric anchor | Product Haar diagonalizes location and character. Stationary time covariance and reflected time Gram are different: the latter has exact signed-smear nulls. |
| 15 | Straight-skeleton source loss | A norm-one electric Wilson packet can project to zero under straight blocked skeleton while retaining a nonzero lattice norm at fixed physical time. Its continuum sector is not identified. |
| 16 | Local purity | Product dynamics need no global purity; a local pure marginal does not control the evolved observable when its energy depends on environmental labels. |
| 17 | Alternate IR routes | [One-cube mixing criterion](https://hexagonmath.org/pdf/2610.00341v6#page=22) is conditional on uniform physical mixing. [Center confinement implication](https://arxiv.org/abs/2006.16229) is not a proof of its converse. |
| 18 | Coupling spike | Positive two-state transfer refutes extrapolating an average to a fixed isotropic point. |
| 19 | Spatial flow | [Spatial Wilson flow](https://hexagonmath.org/pdf/2610.00341v6#page=24) preserves slice support of observables, not by itself locality at fixed physical flow length under a worst-case lattice-radius estimate. |
| 20 | Filtered low-band witness | Four same-witness moments and a positive unnormalized contrast can certify low positive energy. A disappearing denominator cannot. |
| 21 | Two-copy source | Replicated log-partition curvature gives exact transmitted variance for one source, with an explicit finite-source derivative reserve. |
| 22 | Owned halo atlas | Ownership by spatial anchor gives a sharp frame bound under Haar; true interacting covariance and observable normalization must replace Haar orthogonality. |
| 23 | Uniform modulus rescue | Wilson third cumulant gives a relative Lipschitz constant proportional to the coupled volume; a volume-uniform anchored three-point sum, not smooth pressure alone, is needed. |
| 24 | Orientation Hessian | Resolve the invisible anisotropy sector explicitly. A sign bound on spatial–temporal mixed covariance would help, but does not follow from same-observable reflection positivity. |
| 25 | RG free-energy derivatives | Bałaban’s [stability theorem](https://doi.org/10.1007/BF01238433) does not give a uniform local-source complex disk. For a nonlinear coupling path include the explicit second-derivative contact term before interpreting the Hessian as a covariance. |
| 26 | Atlas and replicas | Merge support ownership with relative matched source Hessians. Independent mixtures of phase labels leave static variance even in a replica-difference covariance; same-phase pairing or a justified zero-energy filter is required. |
