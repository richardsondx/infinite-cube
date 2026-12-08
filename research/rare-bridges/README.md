# Rare-block leakage and actual Wilson bridge bounds

**Outcome:** exact criterion separating typical-block estimates from low-energy localization, plus a verified bound for one gauge-invariant class of exceptional spatial clusters in SU(2) Wilson theory. The estimate is uniform in spatial volume and applies to all bare couplings, but the exceptional class is narrow. Neither the typical-region estimate nor the Clay mass gap has been proved.

## 1. Why a small stationary frequency is insufficient

For state space \(\{G,B\}\), let \(\pi(B)=p\), let \(P(G,B)=hp\) and \(P(B,G)=h(1-p)\). This positive reversible transfer has a centered eigenvector \(f=(\mathbf1_B-p)/\sqrt{p(1-p)}\) of eigenvalue \(1-h\). The bad region has frequency \(p\), but carries \(1-p\) of the squared norm of this arbitrarily slow vector. Taking both \(p,h\downarrow0\) refutes any implication from a small stationary frequency alone, even under positivity and reversibility. It is not a Wilson configuration or a counterexample to Yang–Mills.

## 2. A bridge criterion that does control every low-energy state

Let \(T=e^{-a_tH}\) be the ground-state Markov transfer of the finite-volume model on \(L^2(\pi)\), and let \(M_B\) be multiplication by the indicator of an exceptional set \(B\). Suppose for an integer \(s\ge1\) the actual stationary two-sided bridge satisfies
\[
\Pr\{X_s\in B\mid X_0=x,X_{2s}=y\}\le\eta
\]
for almost all endpoints. The nonnegative integral kernel of \(T^s M_B T^s\) is bounded pointwise by \(\eta\) times that of \(T^{2s}\). We do **not** infer Loewner order from pointwise order. Taking absolute values of a test vector and using \(\|T^{2s}\|\le1\) gives
\[
\|M_B T^s\|^2=\|T^sM_B T^s\|\le\eta,\qquad
\|M_B\mathbf1_{[0,E]}(H)\|^2\le e^{2sa_t E}\eta.
\]
The second step uses the bounded inverse of \(T^s\) on the indicated energy band. Thus an actual conditional bridge bound, unlike a stationary frequency, rules out concentration of *any* low-energy vector on \(B\), without assuming anything about a chosen word family.

Here is a fixed-physical-time target for the missing good part. Write \(G=B^c\). Assume the Dirichlet form of \(T^n\) dominates \(\gamma\int_G|f-\pi_G(f)|^2\,d\pi\) for all \(f\), where \(\pi_G(f)\) is the mean on \(G\) (a sufficient source is a separately proved Poincaré bound for the good-good part of its jump kernel). If \(f\) is a unit vector orthogonal to the vacuum, then
\[
\int_G |f-\pi_G(f)|^2 d\pi
=1-\|M_Bf\|^2-\frac{|\int_B f\,d\pi|^2}{\pi(G)}
\ge 1-\frac{\|M_B f\|^2}{\pi(G)}.
\]
Therefore there is no nonzero centered spectral mass in \([0,E]\) whenever
\[
1-e^{-na_t E}<\gamma\bigl(1-e^{2sa_t E}\eta/\pi(G)\bigr).
\]
This is a sufficient condition, not a statement that the Wilson good-good bound holds. A local bad event uses no exterior-volume factor; summing local events over a whole volume does not automatically preserve a useful global bound.

## 3. A real SU(2) Wilson bridge estimate

Work on a periodic spatial cube of side at least four, with spatial and temporal couplings \(\beta_s,\beta_t\ge0\). In temporal gauge write \(K=MCM\) as in the [previous volume-uniform control](../volume-uniform-thermal/README.md) and use its unique positive ground state. In a stationary triple \(X_{-1},X_0,X_1\), conditional on the two time endpoints, the density of the middle slice is proportional to
\[
M^2(X_0) C(X_{-1},X_0) C(X_0,X_1).
\]
The factors of the ground-state wavefunction are at the external endpoints and cancel in this conditional law.

Condition further on all but one spatial link \(q\) in the middle slice. Identify SU(2) with the unit quaternions \(S^3\). Each normalized trace involving that link is a linear function \(v\cdot q\), with \(|v|=1\). Four spatial plaquettes and two temporal factors give a density proportional to \(e^{b\cdot q}\) with \(|b|\le 4\beta_s+2\beta_t=:D\). This holds for arbitrary fixed exterior values, not only typical fields.

Take any geodesic cap of radius \(r=\delta/\sqrt{1+D}\), \(0<\delta\le1\), on the unit-quaternion sphere. Haar cap measure is at most \(2r^3/(3\pi)\). A cap of radius \(s_0=(1+D)^{-1/2}\) around the tilt maximum has Haar measure at least \(8s_0^3/(3\pi^3)\), from \(\sin \theta\ge2\theta/\pi\) for \(0\le\theta\le1\). Throughout that cap the relative density before normalization is at least \(e^{-1/2}\). If \(b=0\) choose any point as the tilt maximum. Thus the conditional cap probability is at most
\[
p=5\delta^3.
\]
For a spatial plaquette whose holonomy lies in a cap around the center element \(-I\), the condition is gauge invariant and restricts any one of its links to a cap of the same radius (left/right multiplication and inversion are isometries). The same reasoning works for \(+I\). It does not bound a broad region like every plaquette with negative trace.

Let \(B_m\) be the event that a specified root spatial plaquette is in an edge-connected set of \(m\) marked plaquettes in the middle slice, marked by the cap around \(-I\). The edge-sharing plaquette graph has degree at most 12. Any set of \(m\) plaquettes contains an edge-disjoint subfamily of at least \(\lceil m/13\rceil\) by greedy selection. Pick a separate link in each such plaquette. Iteratively condition on the complement of that link and on the time endpoints: the remaining selected plaquette events do not use that link. This multiplies the probability bound without an independence assumption. A canonical depth-first spanning-tree walk of length \(2(m-1)\) gives at most \(12^{2(m-1)}\) connected sets through the root. Consequently, uniformly over both time endpoints,
\[
\Pr(B_m\mid X_{-1},X_1)\le
\eta_m:=\min\{1,144^{m-1}p^{\lceil m/13\rceil}\}.
\]
A fixed \(\delta=2^{-38}\) gives the simple envelope \(2^{-m}\), by checking the exact inequality \(144^{13}p<2^{-13}\). In particular,
\[
\|M_{B_m}\mathbf1_{[0,E]}(H)\|^2\le e^{2a_t E}2^{-m}.
\]
This is a low-energy leakage bound on the actual gauge-invariant exceptional event, with no box-size factor, and it survives a weak bare-coupling sequence for that same scale-adjusted event. It is **not** a bound on generic block irregularities at weak coupling. The explicit cap is extremely narrow, the estimate is anchored at one root, and summing over roots would require another argument. Nothing here supplies the good-good Dirichlet inequality on a dense family.

### Explicit failure of the broad-event one-link strategy

For a chosen central spatial link, set each of the four opposite links in its incident spatial plaquettes to $-I$, and all other links on those plaquettes except the chosen link to $I$. On an $L\ge4$ cubic torus those opposite links are distinct. Pin the chosen link to $-I$ at both neighboring time slices. Its six conditional terms then all favor $-I$, so at isotropic $\beta_s=\beta_t=\beta$ the exact conditional density is proportional to $e^{6\beta\cos\theta}$, with $\theta$ the angle from $-I$. For a fixed-radius cap $0<r<\pi$ about $-I$ the complement probability is at most
$$
\mathrm{Haar}\{\theta<r/2\}^{-1}e^{-6\beta(\cos(r/2)-\cos r)},
$$
which tends to zero. For each finite $\beta$ continuity makes the same adverse behavior possible on open neighborhoods of the chosen exterior. So one cannot get a small uniform *single-link conditional* bound for fixed negative-trace thresholds just by choosing a different constant. Conditioning on all the other links is stronger than conditioning on the two time endpoints alone. This calculation does **not** rule out an averaged or multi-link bridge estimate for the broad event; it identifies exactly which conditioning has to be relaxed.

## Reproduce

~~~sh
python infinite_cube.py rare-bridge --size 64 --quadrature
~~~

The CLI checks the exact rare-state counterexample and the rational cluster margin. Optional deterministic quadrature evaluates genuine one-link conditional cap probabilities for many allowed tilt magnitudes and orientations. It checks the local formula, not the Wilson vacuum or full block transmission. Next test: replace the cap proxy by a predeclared bad-block event that actually detects failure of a coarse spatial contraction, then obtain a bound in the same two-sided transfer law; separately prove the good-good estimate. Do not substitute frequencies from ordinary sweeps for either requirement.

References: [Lüscher's positive Wilson transfer](https://doi.org/10.1007/BF01614090); [Creutz on SU(2) lattice gauge calculations](https://doi.org/10.1103/PhysRevD.21.2308); [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
