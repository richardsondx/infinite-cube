# A volume-uniform anisotropic Wilson transfer bound

**Result.** Fix the spatial lattice spacing. On any periodic cubic spatial lattice of side $L\ge4$, take anisotropic SU(2) Wilson couplings
$$
a_t=1/N,\qquad \beta_t=N,\qquad \beta_s=\kappa/N,\qquad 0<\kappa\le2^{-20},
$$
for integer $N\ge1$. Then the normalized ground-state transfer $T$ satisfies
$$
\|(I-\Pi_0)T^n(I-\Pi_0)\|\le \exp[-n/(258N)]\qquad(n\ge1).
$$
In particular the contraction at one unit of physical Euclidean time is bounded by the **same** $e^{-1/258}<1$ for every spatial volume and every $N$. This is an analytic bound, not a Monte Carlo mass fit. The spatial action per unit physical time, $\beta_s/a_t=\kappa$, is positive and independent of the spatial volume. The bound is deliberately conservative.

This removes the *exterior volume penalty* in a small-interaction anisotropic regime. It does **not** establish the Clay mass gap: spatial lattice spacing has not gone to zero, the isotropic weak-coupling tuning is not covered, and the required continuum theory has not been constructed. This note is not a priority claim about strong-coupling results.

## 1. Reference temporal bridge

In temporal gauge write the positive operator $K=MCM$, where $M^2=e^{\beta_s S}$, $S$ is the sum of half-traces of normalized spatial plaquettes, and $C$ is the product of single-link Haar convolution kernels $c(u)\propto e^{\beta_t\operatorname{Re}\operatorname{tr}(u)/2}$. For algebra below use the full spatial-link $L^2$ space; the physical Wilson transfer is its gauge-invariant restriction (the gauge projector commutes with these operators). The repeated kernel of $K$ around a ring is a convenient auxiliary Gibbs law with fixed temporal gauge, not an identification of a finite thermal trace in the full space with a trace restricted to gauge invariants.

For spin $k/2$ the temporal convolution eigenvalue is $c_k=I_{k+1}(N)/I_1(N)$, bounded by $(1+3/(2N))^{-k}$. One proof uses $I_{j+1}/I_j$ and the Riccati barrier $x/(x+j+1/2)$ for $j\ge1$; see [NIST recurrences](https://dlmf.nist.gov/10.29). The positive central Fourier series and $|\chi_{k/2}|\le k+1$ imply for $s=8N$
$$
\|c^{*s}-1\|_\infty\le (1+z)/(1-z)^3-1 < 1/256,\qquad z=(2/5)^8.
$$
Indeed $(1+3/(2N))^N\ge5/2$ and $\sum_{k\ge0}(k+1)^2 z^k=(1+z)/(1-z)^3$.

Consider a block of $b=128N$ consecutive sites of **one spatial link's worldline**, with two fixed external endpoints. In the bare bridge, changing the left endpoint while keeping the right endpoint fixed changes the marginal of the site $s$ steps from the left by total variation at most $2/255$. To see this, for either left endpoint the density of that marginal relative to the normalized right-hand kernel is between $(1-\epsilon)/(1+\epsilon)$ and $(1+\epsilon)/(1-\epsilon)$, $\epsilon=1/256$; each is within $\epsilon/(1-\epsilon)$ in TV of the common reference. Maximal coupling at site $s$ lets the entire suffix agree upon a match. The expected unweighted number of disagreements in this block is at most $s+(2/255)b$. The right endpoint is symmetric.

## 2. Compare actual conditional block updates

Given the other worldlines, the block law differs from its bare bridge by a spatial factor of log-oscillation at most $8\beta_s b$: a spatial link belongs to four plaquettes, each half-trace lies in $[-1,1]$. For measures whose density ratio has log-oscillation at most $u$, total variation is at most $e^u-1$; for $0\le u\le1/2$ use $e^u-1\le 2u$. Thus this tilt costs at most $16\kappa b/N$ in TV. Compare the two tilted bridges to their two unweighted references, and glue the couplings. When one temporal endpoint changes the block's expected number of disagreements is at most
$$
s+ (2/255)b + 32\kappa b^2/N.
$$
When a spatial neighbor at a single time changes, only incident spatial factors at that time change. At most four such plaquettes contribute to the log-ratio, of oscillation at most $16\kappa/N$. The expected block disagreements are at most $32\kappa b/N$, by a maximal coupling of the full paths. Neither result involves the number of spatial links.

For one differing spacetime site $x$, at most two blocks of its own link are affected through endpoints. At most 12 other spatial links can share a plaquette with it; on each one at most $b$ block starts can contain its time coordinate. Updating a block containing $x$ with identical exteriors makes those updated configurations identical. Comparing conditional laws by changing one exterior coordinate at a time and using the triangle inequality for expected Hamming distance, the total influence on updated sites, summed over block choices, is at most
$$
I_x \le 2s + (4/255)b + 448\kappa b^2/N < b/4.
$$
This compares exact conditional laws even if the coupling is not implementable as an efficient Monte Carlo update.

## 3. From Gibbs mixing to the physical transfer (not an update-time gap)

Take a temporal ring of $M>2b+2$ slices. Compare two Gibbs laws for the repeated $K$ kernel, with the complete slice at time zero pinned to arbitrary values $u$ and $v$, respectively. Resample a randomly chosen length-$b$ block on one spatial link, using only blocks avoiding the pinned slice. Both pinned Gibbs laws are invariant under their respective heat-bath resampling. The coupling is an auxiliary tool for estimating static conditional correlations; its update index is not Euclidean time.

Give a spacetime site at ring distance $d$ from the pin the weight $w=\exp(\gamma d/N)$ for $\gamma=1/258$. An influence travels at most $b+1$ temporal steps, so the ratio of its weights is at most $e^{\gamma(b+1)/N}\le e^{1/2}<2$. Thus total weighted influence from each source site is $< bw_x/2$. Each site whose distance from the pin is at least $b$ occurs in exactly $b$ allowed blocks. Call these the core; the remainder of the ring is a near-pin band with $\sum_{\rm near}w_x \le (2b+1)(3L^3)e^{\gamma b/N}$, independent of total time extent $M$.

Write $D=\sum_x w_x\mathbf1(X_x\ne Y_x)$ and split into core and near parts. Conditional drift under the coupled update is at most
$$
\big[-(b/2)D_{\rm core}+(b/2)D_{\rm near}\big]/\#\{\text{allowed blocks}\}.
$$
For arbitrary configurations this follows by resetting disagreements inside the chosen block, then estimating disagreements created by its exterior via the influence bounds. Start each chain in its own pinned Gibbs measure. Sum the drift and take time averages of the joint couplings; for each fixed finite ring the finite initial $D$ divided by number of updates tends to zero. This gives couplings with expected $D_{\rm core}$ at most $\sum_{\rm near}w_x$ up to arbitrarily small error. It does not require an invariant joint coupling.

A bounded function $F$ of slice at time distance $d\ge b$ then has conditional expectation with oscillation in the pinned value bounded by $2\|F\|_\infty e^{-\gamma d/N}\sum_{\rm near}w_x$. Multiply by a bounded function $G$ of slice zero and integrate over the pin to bound its connected correlation by a constant times $e^{-\gamma d/N}$. The prefactor is allowed to depend on the finite spatial volume and $N$; the rate does not.

Finally take $M\to\infty$ at fixed $L,N,d$. The positive trace-class transfer with strictly positive kernel has a unique positive top vector, invariant under spatial gauge transformations, and the repeated-kernel trace converges to its ground-state correlations. This gives the same bound on $\langle f,T^n f\rangle$ for each bounded centered state $f=F\Omega-\langle\Omega,F\Omega\rangle\Omega$, at all large integer $n$; use $G=F^*$ in the covariance bound. By positivity and the spectral theorem any spectral weight of this vector at $r>e^{-\gamma/N}$ would produce a lower term growing relative to the exponential estimate as $n\to\infty$. Hence that band has zero spectral weight for the bounded centered vectors, which are dense (the invariant measure is $|\Omega|^2$ times Haar). Restricting the result to gauge-invariant vectors gives the asserted physical-sector fixed-time bound. No prefactor needs to pass a spatial-volume limit to prove the **uniform finite-volume** spectral inequality.

## Reproduce and see the limit of the result

Run:

~~~sh
python research/volume-uniform-thermal/check.py
~~~

The program checks the rational numerical margins and explicit block coverage on representative rings. The probabilistic and operator argument is in this note, not delegated to the script. The step count $128N$ keeps the block duration fixed in physical units. This is why the number of microslice neighbors can grow without making the spatial contribution extensive in volume.

The key requirement is small $\kappa=\beta_s/a_t$. The proof does not survive simply setting the Wilson couplings equal and both large. In fact the raw oscillation used above is sharp as a worst-case comparison: pin all neighboring links to the identity at every time of a single-link block. Every incident half-trace is then the half-trace of the updated link or its inverse. Paths with every interior link equal to $+I$ or every one equal to $-I$ give log weights differing by exactly $8eta_s b$, and the strictly positive reference bridge has full support, so these are also the essential extrema. Better constants in that raw supremum alone cannot make the comparison small on the isotropic trajectory. The next test is to block gauge-invariant **spatial** variables as well and re-establish a comparable small conditional influence at a fixed spatial scale along a genuine tuning trajectory. That requires a new estimate, not another numerical extrapolation.

Sources: [Lüscher’s Wilson transfer construction](https://doi.org/10.1007/BF01614090), [Creutz on temporal gauge and the physical sector](https://doi.org/10.1103/PhysRevD.15.1128), [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
