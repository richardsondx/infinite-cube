# Spacelike trace: a contact-free test for positive mass below a threshold

**Result:** the same selected scalar trace can be tested for low positive spectral weight using an exact signed combination of spacelike two-point values, rather than extracting a large-time decay rate from an increasingly small signal. The combination can also be formed directly from the separated radial kernel on a finite annulus, with explicit tail estimates. The checker passed exact controls; no actual Wilson spectral band is certified here.

Use the positive Källén–Lehmann mass-squared measure $\rho(ds)$ of the selected trace. The Euclidean spacelike kernel is the Stieltjes transform $\Pi(z)=\int (s+z)^{-1}\rho(ds)$ with subtraction and contact terms understood. See the primary spectral formulation in [Karateev](https://arxiv.org/abs/2012.08538), and the [lattice SU(2) glueball spectral paper](https://doi.org/10.1140/epjc/s10052-022-10213-3) for why an ordinary numerical subtraction/inversion is delicate. The certificate below uses no fit or spectral inversion.

## Choose a sign pattern before looking at the data

Take rational $M^2>0$ as the squared mass threshold, a real polynomial $P$, and distinct positive squared spacelike momenta $z_i$. Define
$$
R(s)=\frac{s^2(s-M^2)P(s)^2}{\prod_i(s+z_i)}
    =\sum_i\frac{w_i}{s+z_i}.
$$
The residues are rational. The factor $s^2$ annihilates a possible massless atom without annihilating any open positive band. $R$ is nonnegative on $s\ge M^2$ and negative or zero on $0<s<M^2$. If a rigorous interval gives
$$
\sum_i w_i\Pi(z_i)<0,
$$
then $\rho((0,M^2))>0$ on this witness. A nonnegative result cannot certify a gap.

Take at least $4+\deg(s^2(s-M^2)P(s)^2)$ nodes. Then $R(s)=O(s^{-4})$, which gives $\sum_i w_i z_i^j=0$ for $j=0,1,2$. Thus a common contact subtraction polynomial of degree at most two cancels exactly before testing the sign. The integral of $R$ against the trace measure is absolutely convergent: the short-distance bound $K(r)=O(r^{-8}/\log^2(1/r))$ and the lower bound $\Delta_{\sqrt{s}}(r)\ge c/r^2$ on $s\le r^{-2}$ give $\rho([0,A])=O(A^3/\log^2 A)$ for large $A$. Larger subtraction orders can be requested when an input law calls for them. The checker normalizes weights by their absolute sum to show the absolute contrast/error scale and checks the moment cancellations exactly.

## Better input: a contact-free radial integral

Let $J(z,r)$ be the spherical average of $\cos(r\sqrt z\,n_1)$ on the unit three-sphere. It is real and bounded by one. Instead of separately enclosing large contact-dependent values, integrate just
$$
2\pi^2\int_0^\infty r^3 K(r)\sum_iw_i J(z_i,r)\,dr .
$$
For each positive mass the spherical Fourier transform of $\Delta_{\sqrt{s}}$ gives $(s+z)^{-1}$. Absolute convergence of the combined radial kernel justifies interchange using the positive mass measure. The $z^0,z^1,z^2$ cancellations kill the Taylor jets through degree four. With $L_1=\sum_i|w_i|$, elementary cosine Taylor remainder gives
$$
\left|\sum_iw_i J(z_i,r)\right|\le
\min\left(L_1,\frac{r^{6}}{6!}\sum_i |w_i|z_i^3\right).
$$
Thus the core below $r_0$ is bounded by the short-distance trace envelope times an integrable $r/\log^2(1/r)$ factor. For $r\ge R$ the [Ward infrared envelope](../long-time-trace/ward-infrared.md) gives an $O(R^{-2})$ integrated remainder using only $|J|\le1$. A quantitative constant for that tail can be obtained from an upper enclosure for the inverse-mass moment on $0<s\le1$ and the finite radial value $K(1)$: the massive part $s>1$ is bounded by $e^{-(r-1)}K(1)$ by positivity of its time-Laplace representation.

The exact remaining input is therefore **selected, matched Wilson/continuum enclosures on an annulus**, with numerical constants for the core and tail, or an equivalent enclosure of the spacelike contrast. The existence of a finite Ward moment does not give its numerical enclosure. Neither mixing phases nor using independent fitted lattice masses is a substitute for these inputs.

```sh
python research/spacelike-trace/check.py --control
python research/spacelike-trace/check.py --manifest selected-spacelike-enclosures.json
```

The manifest kind is `externally-enclosed-selected-spacelike-trace`, with `nodes` as `[z, lower, upper]`, `mass_threshold_squared`, and `polynomial` coefficients in ascending order. Alternatively supply `momenta_squared` and an `annulus` object containing `interval` for the normalized annulus integral (weights have absolute sum 1), `core_radius`, `tail_radius`, `uv_upper_A` for $K(r)\le A r^{-8}$ in the core, and `ir_upper_B` for $K(r)\le B r^{-6}$ in the tail. The checker adds rational reserves to the signed annulus interval. The exact control includes a massless atom, an arbitrary quadratic contact polynomial, a unit heavy atom at $s=4$, and a small positive atom at $s=1/4$. A polynomial with a root at 4 removes the heavy term; the stencil cancels the contact and massless terms and attests the soft band below $M^2=1$. Removing the soft atom makes the result inconclusive. The absolute normalized contrast on this intentionally hard control is very small, explicitly exposing the needed input accuracy instead of treating a noisy fit as a certificate.

To refute a trace gap on one construction, obtain certified bands below thresholds tending to zero for the same selected witness. Refuting a positive floor in one construction is not the negation of the existential Clay problem.

## From rigorously enclosed values to the entire annulus

`radial_enclose.py` converts point intervals into an annulus interval without assuming a fitted spline. The selected scalar radial kernel is nonnegative and nonincreasing. On every bin the right endpoint gives a lower bound and the left endpoint an upper bound. For the oscillatory weight, expand the spherical cosine average in rational Taylor coefficients
$$
J(z,r)=\sum_{k\ge0}\frac{(-z)^k r^{2k}}{4^k k!(k+1)!}.
$$
The absolute remainder after order $k=n$ is bounded by the next unsigned coefficient using the cosine remainder averaged over the sphere. The sine remainder similarly bounds the derivative; the implementation combines weights **before** estimating derivatives, preserving the cancelled low-order terms. Integrate the signed polynomial exactly and bound the residual using both the width of the radial interval and the bound on the absolute oscillatory weight. A rational sphere-area enclosure and the separate core and tail reserves complete the sign test. The output ranks the five shells contributing the largest uncertainty, rather than asking for more samples indiscriminately.

```sh
python research/spacelike-trace/radial_enclose.py --control
python research/spacelike-trace/radial_enclose.py --manifest selected-radial-shells.json
```

Input kind: `externally-enclosed-selected-radial-shells`; supply `momenta_squared`, `mass_threshold_squared`, `polynomial`, ordered `points` as `[r, lower, upper]`, `uv_upper_A`, `ir_upper_B`, and optional `terms` (default 24). All numeric enclosures are rational; the requested core and tail envelopes must actually hold. A control with the known radial function $K(r)=r^{-2}$ on the annulus checks the enclosure against an independently integrated series. This is a quadrature fixture, not a selected Wilson spectral result.

### The actual Wilson input and a selection trap

There is no need to assume pointwise convergence of lattice insertions. At a radius $r$, use two normalized smooth nonnegative radial shells, one entirely below $r$ and one entirely above it, both separated from zero. A left-shell average is an upper bound on $K(r)$; a right-shell average is a lower bound. Their widths can be shrunk and their values are ordinary separated smeared correlations. Alternatively smooth-truncate the full signed radial weight and separately bound the two transitions. These are admissible separated tests in the [assessed Wilson UV-then-volume construction, sections 4–6](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf#page=6). That convergence is initially to the **mixed** Euclidean correlation. It neither evaluates these tests numerically nor by itself supplies a selected-phase error bound. Absolute selected-phase Wilson enclosures and numerical core/tail constants are still missing.

Even if a low-band test is negative in a mixture for every threshold, that need not show one phase is gapless. An explicit control is a mixture of scalar phases indexed by $j\ge1$, of probabilities $2^{-j}$ and individual positive masses $2^{-j}$. Every individual phase has a positive gap, and the mixed mass distribution has nonzero positive weights arbitrarily close to zero. This applies even when all the phase observables are already centered. The disproof ledger must identify the **same** witness across thresholds, not promote a succession of mixed or differently selected phases.

An explicit phase-selection reserve clarifies the next estimate. For a continuous phase-dependent contrast $F(\xi)$ bounded by $B$, a nonnegative central selector $w$ peaked at $\xi_*$ gives
$$
\left|\frac{\int wF\,d\nu}{\int w\,d\nu}-F(\xi_*)\right|
\le \sup_{\xi\in U}|F(\xi)-F(\xi_*)|
   +2B\frac{\int_{X\setminus U}w\,d\nu}{\int_X w\,d\nu}.
$$
If a central bump is bounded above by $a$ outside $U$ and bounded below by $b>a$ on a subregion of phase mass $p>0$, using its $m$-th power bounds the last ratio by $(a/b)^m/p$. This identifies what a quantitative phase-conditioning route must supply: a selector built from the actual central observables, its Wilson approximation, a certified lower $p$, and control of the contrast variation in $U$. An arbitrary choice of phase, or a formal positive-time projection with no quantified convergence, gives none of those numerical inputs.
