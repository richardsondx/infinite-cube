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
