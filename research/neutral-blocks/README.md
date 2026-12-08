# Twelve probes on neutral Wilson block variance

**Result:** exact retained-variance lower bounds for actual finite SU(2) Wilson plaquette-trace probes, including overlapping squared traces sharing a link. The remaining comparison is with the full physical covariance, not with a chosen coefficient norm. No weak-isotropic Wilson or Clay verdict.

| Lane | Adaptive probe | What survived |
|---|---|---|
| A: neutral hinges | A1. Does removing center sensitivity make arbitrary extra pins safe? | **No.** Keep a reference staple fixed; arrange the other staples to tilt a hinge toward the scalar axis or an orthogonal axis. For the squared trace, the two means tend to one and zero while both conditional variances vanish. A boundary mixture keeps order-one variance. Pursue an absolute rather than universal relative conditional estimate. |
| A | A2. Is there a nonzero absolute innovation for the squared trace under every pin? | **Yes.** Tilted Haar disintegration into radial coordinate and independent uniform angular direction gives a lower bound of order $(1+h)^{-2}$ in any reference direction, where $h$ is the tilt. Seek a bound for combinations, not just one trace. |
| A | A3. Can squared traces sharing a hinge be handled without treating them as independent? | **Yes.** They form one traceless symmetric quadratic tensor. The radial, mixed, and angular pieces are mutually orthogonal, yielding the tensor-Frobenius lower bound below. It respects local trace relations. |
| B: topological red team | B1. Do fundamental plaquette signs obey a closed additive flux law? | **No even on one cube.** Commuting SU(2) face angles $2\pi/3,-2\pi/15,\ldots,-2\pi/15$ sum to zero, hence are realizable by link angles on the cube boundary. Exactly one cosine is negative. Ordinary center signs are not a closed two-form even though group Bianchi holds. |
| B | B2. Does an ordinary linear flux arise from a smooth local gauge-invariant scalar near flat links? | **No for compact simple gauge Lie algebras.** The derivative would be an invariant covector on a sum of adjoint representations. Such a covector vanishes since the Lie algebra is perfect. This does not exclude nonlinear or nonlocal flux variables. |
| B | B3. Can a genuine cutoff soft gauge-invariant loop suffice for disproof? | **No.** At the electric anchor $\beta_s=0$, a fixed-physical-shape fundamental loop has Haar norm squared $1/4$ and transfer eigenvalue $(I_2/I_1)^{|C|}$. If $\beta_t a^2\to\infty$ it is soft at fixed physical time, but nonidentical translated loops remain orthogonal. The unsmeared states cannot realize strongly continuous spatial translations in a common continuum identification; ordinary spatial Riemann smears vanish. This anisotropic example is not a candidate disproof of the matched Wilson construction. |
| C: continuum transfer | C1. Must thermal matching use a small additive error? | **Not always.** The second time difference of a finite periodic self-adjoint two-point function is a positive spectral sum. It dominates the vacuum term divided by the vacuum-normalized partition function. A uniform partition or local dominance bound would suffice; none was established. |
| C | C2. Can local form bounds combine without orthogonal probe patches? | **Yes conditionally.** Diagonal relative slack absorbs off-diagonal defects by a weighted Schur estimate in the physical Gram norm. Absolute errors do not give this comparison. |
| C | C3. Can finitely many patch tests certify a whole cutoff norm? | **Only with tail control.** Positivity glues retained and complement compressions, with full norm at most their sum. A drifting rank-one spike passes every fixed initial finite span while the full norm stays one. Such a spike may vanish in the continuum, so it is not a soft-state witness there. |
| D: linear spatial traces | D1. Can linear trace innovations be bounded regardless of actual Wilson exterior pins? | **Yes.** Every tilted SU(2) Haar law has smallest quaternion covariance eigenvalue at least $2^{-16}(1+h)^{-2}$. This controls any frozen-staple linear combination, not just a single plaquette. |
| D | D2. Can that lower bound sum over macro-blocks and retain signs/collective effects? | **Yes on the periodic cutoff.** Six microscopic colors are used **inside** each physical block purely to lower-bound its variance, not as the physical cover. Translation and spatial cubic symmetry turn the derivative vector into a signed adjacent-plaquette coefficient sum. For one orientation at small momentum the numerator stays nonzero on every mesh. |
| D | D3. What is the exact physical comparison this leaves? | **A structure-factor bound.** On this sector it suffices to bound the full variance by a constant times the same incidence form divided by $(1+6\beta)^2$. The formula is blind at simultaneous Nyquist in both plaquette directions, not at low physical momentum. No uniform covariance comparison or dense time-smeared extension was proved. |

## Exact finite-Wilson linear trace bound

Use the periodic four-dimensional isotropic SU(2) Wilson weight with normalized fundamental trace, and spatial cubic symmetry (the time period need not equal the spatial sizes). Set $F_w=\sum_p w_p\operatorname{ReTr}U_p/2$ for spatial midpoint plaquettes and real weights. Let $t_\beta$ be the common expectation of their normalized trace. At a link $e$, with all other links fixed, the conditional Wilson law is Haar measure on the unit quaternion $q$ tilted by $e^{h u\cdot q}$ with $h\le6\beta$. The $q$-dependent part of $F_w$ is $\ell_e\cdot q$.

For the tilt axis, the first coordinate $t$ has density proportional to $e^{ht}\sqrt{1-t^2}$. For $h\ge1$ the variable $z=h(1-t)$ has density proportional to $e^{-z}\sqrt{z(2-z/h)}$ on $[0,2h]$. The normalizer is at most $2$ and the density before normalization is at least $1/9$ on both intervals $[1/8,1/4]$ and $[3/4,1]$. They are separated by at least $1/2$. Consequently $\operatorname{Var}(t)\ge h^{-2}/41472$. In a transverse direction the variance is $\mathbb E(1-t^2)/3$, bounded from below using the second interval. For $0\le h\le1$ compare to the Haar covariance using density ratio at least $e^{-2}$. Together these give the uniform constant $2^{-16}(1+h)^{-2}$.

Let $B_j$ be expected variance after fixing everything outside released physical color $j$, with each midpoint spatial link covered at least once. Within any physical color further release only one microscopic class: direction and transverse checkerboard parity give six classes (even spatial torus). Keep all other links fixed, including other times. No plaquette touches two released links in that class, so conditional product structure makes the lower bounds additive. The coarser conditioning has larger average conditional variance. Averaging the six microscopic bounds within each physical color and then summing physical colors gives
$$
\sum_j B_j(F_w)\;\ge\;
\frac{2^{-16}t_\beta^2}{6(1+6\beta)^2}
\sum_e\left(\sum_{p\ni e}w_p\right)^2 .
$$
Indeed $\ell_e\cdot q=\sum_{p\ni e}w_p\operatorname{ReTr}U_p/2$ and Jensen gives $\mathbb E\|\ell_e\|^2\ge t_\beta^2(\sum_{p\ni e}w_p)^2$. The same formula holds for complex Fourier coefficients with squared moduli. Uniformly in periodic volume, $t_\beta\to1$ as $\beta\to\infty$: restricting every link to a ball of radius $\beta^{-1/2}$ about the identity gives $-\log Z\le O(P\log\beta)$ for the Wilson action written as a sum of deficits, and convexity gives $\beta\mathbb E S\le-\log Z$. To use a common bound on spatial plaquettes when time and space sizes differ, bound their sum by the nonnegative total action and use the fixed ratio of spatial to all plaquettes. No rate higher than $O(\log\beta/\beta)$ is asserted by this argument.

For Fourier weights in a single orientation $\mu\nu$ the incidence form is
$4[\cos^2(ak_\mu/2)+\cos^2(ak_\nu/2)]\|w\|_2^2$.
This lower bound has the right volume dependence for low physical momentum, but it is not yet relative to $\operatorname{Var}F_w$. In particular it says nothing about a high-frequency direction where its own right-hand side vanishes.

For squared traces at one exposed hinge write the combination as $q^TQq$ modulo constants, with $Q$ traceless symmetric. In coordinates along the tilt decompose $Q$ into scalar $s$, mixed vector $u$, and spatial traceless tensor $D$. Uniform angular integration gives variance
$$
(16/9)|s|^2\operatorname{Var}(t^2)+(4/3)\|u\|^2\mathbb E[t^2(1-t^2)]
 +(2/15)\|D\|_F^2\mathbb E[(1-t^2)^2].
$$
The same two radial intervals, plus Haar comparison at small tilt, give a lower bound by $c(1+h)^{-2}\|Q\|_F^2$ for numerical $c>0$. If each term touches at most one hinge in a released class, these nonnegative conditional contributions add; for more general loop words, one must check multi-hinge terms rather than assume additivity.

**Decision:** for actual Wilson, target the upper covariance comparison on matched physical trace combinations, not merely a sharper microscopic innovation lower bound. The corresponding periodic-to-continuum estimates and transmitted separator bound remain separate. [Official Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

Run `python research/neutral-blocks/check.py` to check the incidence identity, coloring and cube sign control.
