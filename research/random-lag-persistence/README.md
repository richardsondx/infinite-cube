# Randomized-lag persistence on an interacting SU(2) Wilson lattice

**Result.** There is a broad, gauge-invariant plaquette event for which repeated-visit decay can be proved on the actual Wilson transfer, uniformly in spatial volume and temporal refinement, at fixed spatial mesh and small **nonzero** anisotropic spatial interaction. The estimate uses random observation times within a fixed physical window. It does not cover fixed lags inside that window, spatial refinement, or the isotropic continuum trajectory.

Set $a_t=1/N$, $\beta_t=N$, $\beta_s=\kappa/N$, $0<\kappa\le2^{-20}$, with $N$ a positive integer. Let $B$ be the event that a specified elementary spatial plaquette has $\mathrm{Re\,tr}\,U_p<0$. On each finite spatial torus of side $L\ge4$, for the true normalized stationary Wilson transfer $T$, take
$$
R_J=\frac1N\sum_{j=JN}^{JN+N-1}T^j.
$$
There is one integer $J$, independent of both $L,N$, such that $R_J\mathbf1_B\le41/64$ pointwise. Choose each observation lag independently and uniformly in the displayed range. The chance of a visit to $B$ at all $m$ observations, from any starting slice, is then at most $(41/64)^m$ by the Markov property.

## 1. Local mixing without losing a factor of $N$

Start with the [volume-uniform overlap argument](../volume-uniform-thermal/README.md). Work on an auxiliary temporal ring conditioned on a completely pinned slice; compare two arbitrary pins. Update overlapping blocks of length $b=128N$ on individual spatial-link worldlines. The unweighted influence summed over available blocks is at most $(6377/32640)b$ per differing site. Outside a band at ring distance less than $b$ from the pin, every site occurs in exactly $b$ allowed blocks. Inside that band the coverage may be smaller.

Change its disagreement weight to
$$
w(e,t)=e^{\gamma d_{\rm ring}(t,0)/N}\,(4/5)^{d_{\rm link}(e,S)},\quad \gamma=1/258.
$$
Here $S$ is the four-link support of the target plaquette and link distance is graph distance along links sharing a spatial plaquette. Every influence travels at most $b+1$ temporal steps and at most one link-graph step. The earlier temporal factor is strictly below 2, and the new spatial factor is at most $5/4$. Thus weighted influence is at most $(5/2)(6377/32640) b\,w(e,t)<b\,w(e,t)/2$. The same coupled-update drift controls expected weighted core disagreements by total near-pin weight, with arbitrarily small additional error by averaging updates with both marginals stationary.

For each root, all links of graph distance $k$ have lattice anchor within coordinate distance $k+1$; there are at most $3(2k+3)^3$ possibilities, even on a periodic quotient. Hence
$$
A_S:=\sum_e(4/5)^{d_{\rm link}(e,S)}\le 3|S|\sum_{k\ge0}(2k+3)^3(4/5)^k=:A.
$$
The near-pin weight is at most $514NA$. By taking a ring longer than $2(JN+N+b+1)$, the $N$ observation times all lie in the core and each target support link has weight at least $e^{\gamma J}$ (take $J\ge128$). Use **one coupling of the full paths** for all the observation times. Summing the probability of differing at the target support over those times and dividing by $N$ cancels the near-band factor of $N$. Thus the range of the averaged conditional event probabilities over all pin values is at most
$$
514 A\,e^{-J/258}.
$$
This is not a bound for every individual lag. The average is part of the test, not a proxy for a deterministic lag.

At each fixed $L,N$, first send temporal circumference to infinity. The positive compact transfer has a simple strictly positive leading vector; for fixed positive lag the pinned trace-kernel conditional converges to the stationary Markov law starting from the pin. For example, normalize by its top eigenvalue and insert one kernel at each end; the remainder of the powers converges in operator norm, while the kernel columns are uniformly bounded in $L^2$. The convergence is uniform in the pinned value at each fixed cutoff because the leading vector has positive minimum. The gauge-invariant stationary law agrees with the physical transfer restriction. The prefactor $514A$ already does not depend on the spatial volume or time mesh. By stationarity the mean of the averaged conditional probability is $\pi(B)$, so the pointwise upper bound is $\pi(B)+514 A e^{-J/258}$.

## 2. Control a genuinely broad event, not just a microscopic cap

Keep a single worldline block whose endpoints are $-8N$ and $+8N$, around a chosen plaquette link at time zero. Condition on its two endpoints and all other links. In the bare bridge the midpoint density relative to Haar is bounded by $(257/255)^2$: each $8N$-fold temporal kernel differs from Haar density by less than $1/256$, as shown in the previous overlap proof. The interacting bridge is a tilt by the spatial action involving this one link. Its log-oscillation is at most $8\beta_s(16N-1)\le128\kappa$. The fully normalized conditional midpoint density is thus bounded by
$$
(257/255)^2 e^{128\kappa}\le(257/255)^2(8192/8191).
$$
Multiplying a Haar link by the other three fixed links of the plaquette preserves Haar measure. Exactly half of Haar SU(2) has negative trace. The last bound therefore gives $\pi(B)<33/64$, without requiring a microscopic cap. Choose $J$ so that $514A(258/259)^J\le1/8$. The CLI verifies this inequality by exact rational arithmetic and produces a deliberately conservative waiting time. This proves $R_J\mathbf1_B\le41/64$.

The symmetric nonnegative kernel of $R_J M_B R_J$ has row sum $R_J\mathbf1_B$; the Schur test gives norm at most $41/64$. Also $R_J$ is a positive function of $H$ and has a bounded inverse on any bounded energy interval, with $R_J^{-1}$ there bounded by $e^{(J+1)E}$. This yields
$$
\|M_B\mathbf1_{[0,E]}(H)\|^2\le (41/64)e^{2(J+1)E}.
$$
There is also a deterministic-lag consequence in the stationary law, but it is an operator bound rather than a pointwise row bound. Because $T$ is positive, $T^j\preceq R_J$ for all $j\ge JN+N-1$. The symmetric compression $M_B R_J M_B$ has norm at most $41/64$ by the same row-sum test. Thus any stationary joint probability of $m$ visits separated by deterministic lags at least $JN+N-1$ is at most $\pi(B)(41/64)^{m-1}$, by multiplying the compressed operators and using their norms. It does not yield the corresponding arbitrary-pinned-start row bound at one deterministic lag.

The wait is large; this last expression is useful only for very small $E$. It is a leakage bound for this event, not a mass estimate. In particular it is not a proof of the independent good-region Dirichlet bound on a dense family at weak isotropic tuning.

## 3. What the CLI checks, and how to continue

~~~sh
python infinite_cube.py random-lag-bound --support-links 4
~~~

The output checks the exact numerical envelope and reports which times and couplings are actually proved. It does not turn ordinary periodic samples into a certified worst-endpoint probability. To keep numerical experiments honest, set the spatial and temporal bare couplings independently; even holding their ratio fixed is not an interacting continuum calibration. A finite anisotropic pilot checks that sampler behavior matches the specified action, not that the long certified waiting window was simulated.

**Next test:** use a spatial block with a physically meaningful coarse bad event along weak isotropic tuning; seek decay of endpoint-weighted repeated visits without the small-interaction tilt. Also evaluate the independent good-good fixed-time Dirichlet comparison. A positive result along the present anisotropic path does not transfer automatically.

References: [Lüscher’s Wilson transfer construction](https://doi.org/10.1007/BF01614090); [previous exact coupling and constants](../volume-uniform-thermal/README.md); [Clay problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
