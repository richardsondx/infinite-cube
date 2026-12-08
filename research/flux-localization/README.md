# Whole-block release must respect flux constraints

**Result:** physical overlap repairs the massive scalar control, but not every constrained field. A massive divergence-free Gaussian curvature field gives an exact volume obstruction to whole-physical-block pin release. It is not a Wilson counterexample. A different equally massive Gaussian control, where the measured curvature is a curl of massive potential variables, avoids the obstruction.

## Exact obstruction

Work on a periodic cubic spatial lattice of spacing $a$ and side $L$, infinite Euclidean lattice time, and give vector fields the usual volume-weighted inner product. Let $B$ be a real edge field restricted to discrete divergence zero with zero spatial mean at each time. On that subspace give it the Gaussian precision $m^2-\Delta_{a,4}$ with $m>0$. Its time-transfer gap is bounded below by $2\operatorname{arsinh}(am/2)/a$ for every $L$. This is a constructed transverse Gaussian model, not Maxwell or Wilson Yang–Mills.

Keep a fixed number of colors of overlapping physical boxes of diameter at most $d$. Within each color the boxes are separated so no edges from different boxes meet at a vertex. For a color $c$, pin the entire $B$ history outside its boxes. Possible linear fluctuations then live in the subspace $S_c$ of divergence-free fields supported in those boxes. The spatial sum of each component of a fluctuation in one contractible box is zero: pair its discrete divergence with a site function equal to the relevant coordinate on that box, and sum by parts. This condition holds independently in each separated box of a color. In particular the orthogonal projection $P_c$ onto $S_c$ annihilates any test vector constant on each box.

Take the spatial Fourier test $u=e_2 e^{ikx_1}/\sqrt{L^3}$ with $k=2\pi/L$. It has unit norm, is transverse, and has no zero mode. The midpoint observable is the scalar pairing with $B(0)$. Its variance is $V_a(\mu_k)$, where
$$
V_a(s)=1/(s\sqrt{s^2+4/a^2}),\qquad
\mu_k=\sqrt{m^2+4a^{-2}\sin^2(ak/2)}.
$$
This comes from the one-dimensional time Fourier integral. Given the exterior, the Gaussian precision is restricted to the admissible fluctuation subspace. Its spatial part is at least $m^2$, hence its midpoint conditional variance on the test is at most $V_a(m)\|P_cu\|^2$. Subtracting the value of $u$ at a reference point in each box yields $\|P_cu\|^2\le (kd)^2$; outside the color the projection sees nothing. For $N_c$ colors, the retained-to-original variance ratio is therefore bounded above by
$$
N_c(kd)^2 V_a(m)/V_a(\mu_k).
$$
The bound goes to zero in the infinite-volume limit, already at fixed mesh, and the argument excludes the constant flux mode. The result for the complex test implies a real witness by adding the variances of its real and imaginary parts. A positive transfer gap and macroscopic overlap do not imply this block variance factorization.

## Why the choice of field matters

Consider instead three independent massive scalar potential components $A$ with the same precision, and measure $B=\operatorname{curl}_a A$. For the same wave, the curvature variance is $\widehat k^2 V_a(\mu_k)$ with $\widehat k=2\sin(ak/2)/a$, rather than $V_a(\mu_k)$. The suppression is compatible with the fact that a contractible block cannot move a constant flux. In this control there is also a static proof for all curvature probes: release the potential on slightly shrunken overlapping blocks whose stencil of influence lies inside the curvature blocks. Outside curvature history is measurable from outside potential history on the shrunken cover. Less conditioning can only increase the averaged conditional variance. Apply the [Gaussian partition bound to the potential](../pin-release/README.md#why-fixed-physical-padding-fixes-both-free-field-checks), and then this comparison. This proves a positive static retention constant for this control, not a dynamic Wilson estimate.

For SU(2) this linear argument does not transfer to a sum of traced plaquette defects. Set all links in a spatial lattice to the identity except one interior link $\operatorname{diag}(e^{i\theta},e^{-i\theta})$. Each of its four spatial plaquettes contributes $1-\cos\theta$ to the action density; no algebraic zero-sum rule holds for this local change. Non-Abelian plaquette Bianchi constraints use parallel transports and ordered products, not the ordinary divergence constraint in this counterexample. [Primary lattice Bianchi reference](https://doi.org/10.1016/0550-3213(82)90231-0).

## Research decision

Keep fixed physical blocks, but do not infer neutral Wilson variance localization from the scalar proof or from massiveness of a constrained model. Test whether the intended gauge-invariant observables are sensitive to any locally conserved flux, and which link variables may be released without fixing that observable. Compare the susceptibility of the resulting physical probes at small momentum to their actual conditional variance. No Wilson state of small positive energy or cutoff-uniform Wilson block estimate is claimed.

Run `python research/flux-localization/check.py` to reproduce the analytic bounds at a sequence of physical volumes.
