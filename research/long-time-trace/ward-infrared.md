# What conservation buys the selected trace at low mass

**Result:** assuming the covariant conserved stress tensor in the documented selected Wightman construction, its centered trace has no massless one-particle spectral atom, and its low-mass weight obeys
$$
\int_{(0,1]} s^{-2}\rho_\Theta(ds)<\infty,
$$
where $s$ is mass squared and $\rho_\Theta$ is the scalar Källén–Lehmann measure. The absolute scale 1 can be replaced by any finite positive scale. This implies $K(R)=o(R^{-6})$ at large Euclidean separation in four dimensions, but it does **not** imply exponential decay or an empty positive-energy interval. This is a continuum implication using the stated stress-tensor assumptions, not a new finite Wilson estimate or a Lean compilation.

Inputs: the [construction manuscript's tensor and conservation statements](https://mgubi.org/yang-mills-informalization/manuscript/main.html), the [selected trace spectral representation](https://mgubi.org/yang-mills-informalization/outline/notes/VII-2.html#sec-4-1), and the usual positive two-point spectral decomposition of a conserved tensor, also discussed by [Karateev](https://arxiv.org/abs/2012.08538) and [Cappelli, Friedan and Latorre](https://doi.org/10.1016/0550-3213(91)90102-4). Use conservation in the reconstructed **Wightman two-point functions**: it follows from derivative and tensor covariance of the corresponding fields, or by continuing the conserved separated two-point kernel through its analytic tube before taking the Wightman boundary. A distributional Euclidean contact term on its own is not a substitute for that Wightman identity.

## Positive mass: boost the trace component

Use signature $(+---)$ and write $s=p^2$. For a positive mass shell, the mixed spectral measure of $T_{\mu\nu}$ with the scalar trace is fixed by covariance, conservation and its trace. Relative to the positive trace measure, its tensor is
$$
\frac{1}{3}(\eta_{\mu\nu}-p_\mu p_\nu/s).
$$
Indeed on a timelike shell a covariant symmetric tensor relative to a scalar is a linear combination of $\eta$ and $pp$. Transversality fixes their relative coefficient and taking the trace fixes $1/3$. By positivity of the spectral covariance matrix, the modulus squared of this mixed density gives a lower bound on the absolutely continuous part of the diagonal $T_{00}$ spectral measure relative to the trace measure. In particular
$$
d\mu_{00,00}(p)\ \ge\ \frac{|\mathbf p|^4}{9s^2}\,d\mu_{\Theta,\Theta}(p),\qquad s>0 .
$$
The traceless spin-two component can only increase the diagonal. Integrate in a compact energy window with spatial momenta in a nonzero shell, for example $1\le|\mathbf p|\le2$, $0<s\le1$. The mass-shell phase-space factor integrated over that shell is bounded below by a positive constant, and $\mu_{00,00}$ has finite mass there. This proves the inverse-mass moment. In particular $\rho_\Theta((0,u])=o(u^2)$ as $u\downarrow0$.

At the nonzero forward light cone, a massless scalar atom in the trace would give a covariant mixed tensor of the form $A p_\mu p_\nu+B\eta_{\mu\nu}$ relative to the cone measure. These are the two symmetric tensors fixed by the null little group; cross measures are absolutely continuous where the scalar diagonal is, by spectral positivity. Transversality forces $B=0$, and taking the trace then gives zero. Thus there is no such atom. The zero four-momentum vacuum weight is absent separately by centering in the selected vacuum.

## From spectral weight to the actual selected packet

The four-dimensional massive Euclidean kernel is $\Delta_{\sqrt s}(R)=R^{-2}uK_1(u)/(4\pi^2)$ with $u=R\sqrt s$. Consequently
$$
R^6K(R)=\frac{1}{4\pi^2}\int_{(0,\infty)}u^5K_1(u)\,s^{-2}\rho_\Theta(ds).
$$
The multiplier is bounded and tends to zero at each $s>0$ as $R\to\infty$. Apply dominated convergence at low mass using the derived inverse-mass moment; at high mass use exponential Bessel decay and tempered spectral growth. The [radial sandwich](README.md) gives the same power bound for the fixed positive-time trace packet. Equivalently, the packet's energy distribution below $E$ has total weight $o(E^6)$: the mass measure below $E^2$ contributes $o(E^4)$, while integrating spatial momenta on that energy region contributes at most a constant times $E^2$. The fixed smearing is bounded in this energy region.

## Why this is not a gap: a conserved local countercontrol

Take a generalized free scalar $\phi$ with mass-squared atoms at $s_j=2^{-2j}$ weighted by $2^{-j}$, and optionally add a positive high-mass continuum density proportional to $1/\log^2(s)$ for $s\ge e^2$. The local symmetric tensor
$$
S_{\mu\nu}=(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\phi
$$
is identically conserved. Its trace has mass weights $9s^2\rho_\phi(ds)$, so it has the inverse-mass moment and no massless atom, yet nonzero weight arbitrarily near zero. At $R=2^j$ the $j$-th atom alone gives a positive lower bound proportional to $R^{-7}$; this excludes any exponential upper bound. The optional high-mass part has the same leading $R^{-8}\log^{-2}(1/R)$ form at short distances, up to a freely adjustable positive constant. This improvement tensor is **not** a stress tensor generating translations via the full Yang–Mills Ward identity, and the model is not Yang–Mills.

**Decision:** stop trying to deduce exponential decay from conservation and trace short-distance data alone. What would settle the trace branch is a uniform long-distance exponential bound or an actual low-positive spectral witness on this same trace. The Hankel checker tests the disproof direction on exact enclosures; near-zero trace weight can be small by the power above without vanishing. The full translation Ward normalization and matched Wilson dynamics are possible additional inputs, not assumptions this argument silently uses.
