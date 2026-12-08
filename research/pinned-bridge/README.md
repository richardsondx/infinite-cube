# A full-slice Wilson bridge can retain its endpoint curvature

**Status:** exact obstruction for a particular pinned finite Wilson slab, with a separate linearized spatial-refinement calculation. This is not an equilibrium low-energy witness and does not prove or disprove the Clay problem.

## The test

The earlier broad-event obstruction pinned all but one link on the middle slice. The stronger test here pins **only the two temporal endpoint slices** and integrates every interior spatial link against the genuine isotropic SU(2) Wilson slab law. No exterior middle-slice link is held fixed. Can that full conditional bridge forget a weak but nonzero curvature pattern uniformly over endpoint fields?

Take a fixed spatial three-torus of side $L\ge4$, a slab of $2n$ temporal lattice steps, and periodic spatial boundary conditions. Use the temporal-gauge kernel used for the [two-sided bridge estimator](../rare-bridges/README.md), with temporal gauge endpoint representatives specified. The conditional density at coupling $\beta_s=\beta_t=\beta$ is exactly proportional to $e^{-\beta\mathcal A}$, where $\mathcal A$ sums $1-\operatorname{ReTr}(U)/2$ over the temporal plaquettes and the spatial plaquettes at interior times. Spatial endpoint factors are constants in this conditional law. No assumption is made about a gauge-orbit-averaged endpoint law.

## Actual finite-slab obstruction

Fix identical weak endpoint fields
$$
U_{t,2}(x)=\exp(i\varepsilon \sigma_3 v(x)),\quad
v(x)=\cos(2\pi x_1/L),\qquad U_{t,1}=U_{t,3}=I,\quad t\in\{0,2n\}.
$$
Here $\sigma_3=\operatorname{diag}(1,-1)$. At $\varepsilon=0$, the identity throughout the slab is the unique global minimizer: all terms are nonnegative, and every time-link cost vanishes only if the spatial link remains equal to its pinned identity. The Hessian on all interior Lie-algebra coordinates, with the ends fixed, is positive definite from the time part alone. The implicit-function theorem gives a unique critical point near the identity for small real $\varepsilon$. By continuity and compactness of the configuration space, all global minimizers must approach the identity as $\varepsilon\to0$, so this branch is the unique global minimizer for each fixed $L,n$ and sufficiently small $\varepsilon$. This smallness need not be uniform in $L,n$.

In exponential coordinates the quadratic action is the sum of $\tfrac12\|A_{t+1}-A_t\|^2$ over temporal bonds and $\tfrac12\|d_{\rm sp}A_t\|^2$ over interior slices, with $d_{\rm sp}$ the lattice curl. The shear mode above is transverse and has curl-square eigenvalue $\lambda=4\sin^2(\pi/L)>0$: its only nonzero curl comes from the forward difference in $x_1$, and applying the adjoint yields the one-dimensional lattice Laplacian. The derivative of the minimizer at $\varepsilon=0$ is therefore $f_t v\sigma_3$ on direction-2 links, where $f_0=f_{2n}=1$ and
$$
(2+\lambda)f_t-f_{t-1}-f_{t+1}=0,\qquad
f_n=\operatorname{sech}(n\alpha),\quad \alpha=2\operatorname{asinh}(\sin(\pi/L)).
$$
It vanishes on the other directions. Thus an appropriate direction-(1,2) plaquette at the middle has gauge-invariant SU(2) rotation angle $\varepsilon\, f_n|v(x+e_1)-v(x)|+O(\varepsilon^2)$ for positive $\varepsilon$, and its coefficient is nonzero.

Choose a fixed pair $L,n$, a sufficiently small but **fixed nonzero** $\varepsilon$, and a threshold between zero and the minimizing midpoint angle. When $\beta\to\infty$ at these cutoffs, the full pinned bridge concentrates on the unique minimizer: each closed set excluding it has a strictly positive action difference, and a small open neighborhood has positive Haar measure. The probability of crossing the threshold tends to 1 for the nontrivial endpoints and to 0 for identity endpoints. The two endpoint-conditioned distributions of this gauge-invariant observable therefore have total variation tending to 1. This replaces the earlier frozen-spectator witness with an obstruction even when **all** interior links fluctuate. It uses a small nonzero curvature threshold, not the earlier fixed negative-trace event.

## What happens to the linear formula under scaling?

Let $a=R/L$ for a fixed spatial wavelength $R$, and take $na\to s>0$. The first-variation coefficient tends to
$$
\operatorname{sech}(2\pi s/R).
$$
For arbitrarily long wavelengths this tends to 1 at fixed physical half-time $s$. It is the classical linear-response coefficient, not a conclusion about the interacting Wilson continuum measure. The two limits $\varepsilon\to0$ and $\beta\to\infty$ were justified at fixed geometry only. In particular, a fixed discrete angle threshold must not be confused with a fixed renormalized field-strength threshold. The endpoints can also be extremely atypical. Conditional persistence under chosen endpoints does not produce an excited state in the vacuum Hilbert space.

**Next gate:** measure endpoint influence in a norm weighted by the actual joint law of the two endpoints, or prove a good-region transfer comparison with an explicit exception term on the low-energy spectral subspace. The supremum over temporal-gauge endpoint representatives cannot be dismissed merely by making the spatial block update larger. A claim after true spatial refinement requires uniform stationary error estimates and the selected-vacuum identification.

## A replacement test: can the same exceptional event persist?

Write $S_B=T^s M_BT^s$, where $T$ is the actual stationary transfer, $M_B$ the bad-set indicator projection and $s$ an integer step count. It has a symmetric nonnegative kernel. If a positive weight $w$ satisfies $S_Bw\le\eta w$ pointwise, the weighted Schur test gives $\|M_BT^s\|^2=\|S_B\|\le\eta$: use Cauchy–Schwarz on the kernel with the weight $w$, then symmetry. This avoids requiring small bad probability conditional on every pair of temporal endpoints. At finite Wilson cutoffs with a positive-measure event the operator has a continuous strictly positive kernel; its leading positive eigenfunction would give the optimal weight, but the proposal $w$ and its residual must be justified, not guessed from a typical run.

In particular, if $\|S_B^m1\|_\infty\le\eta^m$, take $w=\sum_{j=0}^{m-1}\eta^{-j}S_B^j1$. Direct telescoping gives $S_Bw\le\eta w$. The quantity $S_B^m1(x)$ is the probability, starting at $x$, of visiting $B$ at **every** time $s,3s,\ldots,(2m-1)s$. This is a concrete target for the next block test: a defect may be easy to force once but hard to maintain repeatedly. We need a uniform physical-time estimate on Wilson, not an empirical frequency or uniform positivity of a fitted transition matrix.

There is a sharp elementary control. On a positive reversible two-state chain with stationary bad mass $1/10$ and nontrivial transfer eigenvalue $4/5$, the single bridge conditioned on bad at both endpoints is bad in the middle with probability $1681/1690$. Starting in bad, the one-check probability is $41/50$. Neither is below $3/4$, but the worst two-check joint probability is $6929/12500 < (3/4)^2$, so the weighted certificate proves $\|S_B\|\le3/4$. The actual norm on that toy transfer is $169/250$. This does not guarantee analogous persistence decay in Wilson Yang–Mills.

## Numerical controls

The CLI solves the stationary nonlinear action equations in the symmetric shear sector and checks the predicted midpoint coefficient at small amplitudes; it does not simulate a thermalized gauge vacuum. This sector is exact for the unique perturbative minimizer: global conjugations fixing $\sigma_3$ and spatial translations in $x_2,x_3$ preserve the action and endpoints, so uniqueness puts every link in the commuting centralizer and makes it independent of $x_2,x_3$. Near the identity the direction-1 field has only temporal cost and zero endpoints, while the direction-3 field has temporal and spatial-difference costs with zero endpoints; both vanish at the minimum. The remaining action is the 1+1-dimensional cosine shear action solved by the code.

~~~sh
python infinite_cube.py pinned-bridge --sweep
~~~

Sources: [Lüscher's Wilson transfer construction](https://doi.org/10.1007/BF01614090), [Creutz on gauge fixing and transfer](https://doi.org/10.1103/PhysRevD.15.1128), [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
