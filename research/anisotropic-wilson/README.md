# An explicit anisotropic SU(2) Wilson transfer bound

**Scope.** Research note for periodic spatial cubes of side $L\ge5$, with infinite transfer time. It proves an all-state finite-lattice bound uniform in spatial volume for very unequal couplings. It does not prove a bound on the weak isotropic trajectory or a Clay mass gap. This is not a priority claim.

Let $b=\beta_t\ge1$ and $u=\beta_s\ge0$. The original certificate below gives $r(u)\le4^{-1/\lceil16b\rceil}$ for $u\le1/(17000b)$, where $r$ is the largest excited transfer eigenvalue divided by the vacuum eigenvalue. A sharper version of the same argument gives
$$
r(u)\le4^{-1/\lceil4b\rceil}\qquad (u\le 1/(3200b)).
$$
These estimates are uniform in $L$. Neither range reaches $u=b$.

## Relation to earlier work

- Our [earlier project note](../volume-uniform-thermal/README.md) already gave a volume-uniform anisotropic gap at integer $b$ in a smaller explicit window. The point of this note is a different direct comparison: retain endpoint variables and independent seeds for the exact conditional bridges, then apply a one-site influence bound on that enlarged factor law. It also improves the project's explicit window and rate.
- [Borgs, *Confinement, Deconfinement and Freezing in Lattice Yang–Mills Theories with Continuous Time*, CMP 116 (1988)](https://doi.org/10.1007/BF01225259) is closely related prior art. Its temporal decimation and strong-coupling cluster-expansion method yields a continuous-time mass-gap result. Temporal blocking of anisotropic lattice gauge theory is not claimed as new here. See also [Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8) for lattice strong-coupling results.
- This note uses the original [positive Wilson transfer](https://doi.org/10.1007/BF01614090). The influence process below is a proof device for Euclidean correlations, not the autocorrelation time of a numerical sampler.

## Original conservative certificate

**Proposition.** For periodic spatial SU(2) Wilson transfer, for every spatial side L>=5, let b=beta_t>=1 and ell=ceil(16 b). For 0<=u=beta_s<=1/(17000 b), the normalized physical excited transfer ratio satisfies
    r(u) <= 4^(-1/ell).
This proves a full-state interval uniform in spatial volume and does not follow an eigenbranch. It does not reach isotropy.

**Proof.** In temporal gauge the electric endpoint process is a product over spatial links of Haar-stationary one-link walks. The normalized single-step density is proportional to exp(b Re Tr(g)/2). Its character eigenvalues are r_n=I_(n+1)(b)/I_1(b), n=0,1,..., and |chi_n|<=n+1. By Bessel order log concavity r_n<=x^n with x=I_2(b)/I_1(b) (or use monotonic consecutive ratios by the tilted integral representation). One also has x<=exp[−asinh(3/(2b))]: the Riccati equation is x'=1−x²−3x/b, its positive zero h(b) is increasing, and x~b/4<h~b/3 near zero, so x cannot cross h upward. For b>=1, asinh(3/(2b))>=3/(4b). It follows that x^ell<=e^-12<1/1000 and the ell-step Haar kernel k_ell satisfies
    |k_ell−1| <= sum_{n>=1}(n+1)² (x^ell)^n < .005.

Now keep only time-chunk endpoints on each spatial link and one independent Uniform[0,1] variable per link per chunk. Conditional on both endpoints, sample the entire intermediate one-link electric bridge from this uniform variable (standard measurable randomization on a finite product of compact groups). Under the electric law the bridge variables have product base measure; the endpoint dependence contributes one factor k_ell per link per chunk. Reweight by the actual spatial action. Group all ell occurrences of one spatial plaquette within a chunk into one positive factor. It depends on the four bridge variables and up to eight endpoint links, and the oscillation of its log is at most 2u ell. This is an exact representation, not a Gaussian or decoupled approximation. Use open temporal boundaries before taking the infinite-time limit; endpoint half weights only reduce these bounds.

For a product-base factor measure, the TV influence of one changed neighbor on a single coordinate is bounded by the sum of the log oscillations of factors involving both. To see this, interpolate the two one-site conditionals by tilting with the log likelihood difference g. If the sum is D then |g|<=D. For any event, the derivative under the tilt is its covariance with g, whose absolute value is bounded by D. Integration yields the bound. An endpoint is in at most two temporal factors and up to eight spatial factors, each spatial factor connecting at most eleven other sites; a bridge variable is in at most four spatial factors. The Dobrushin row sum is at most
    2 log(1.005/.995)+176 u ell < 1/4
when u ell<=.001, which is ensured by ell<=17b. Factor neighborhoods change chunk layer by at most one. Iterating the influence matrix bounds truncated correlations of bounded endpoint-slice functions separated by k chunks by C(f,g,L) 4^-k; a fixed additive shift in graph distance is absorbed in C. This follows from the Dobrushin comparison expansion: the matrix tail starts at the graph distance and its rows sum to at most a geometric tail.

For fixed finite L, remove time boundaries, using the positive temporal-gauge transfer and its simple positive Perron eigenfunction. The Perron vector is physical because time-independent spatial gauge transformations commute with transfer and preserve positivity. Bounded slice functions multiplied by that Perron vector are dense in the physical state space. Apply the spectral theorem to each centered autocorrelation: any weight at normalized transfer eigenvalue strictly above 4^(-1/ell) contradicts the decay as k->infinity. This gives the asserted all-state bound, even though the prefactor depends on L.

**What this actually bounds.** From the electric endpoint to any u in the above interval,
    log r(u)−log r(0) <= −(log 4)/ell−4 log(I_2/I_1).
This covers a coupling interval of order 1/b uniformly in L, rather than the earlier sufficient perturbative window of order 1/(b N_p). This is a dimensionless lattice-step estimate. Physical time requires a matched anisotropic scale; at fixed spatial mesh, choosing temporal spacing proportional to 1/b gives a nonzero floor on the stated anisotropic trajectory. At u=b, the bare factor bound contains u ell=O(b²) and is unusable. The precise missing mechanism is a bound on the **renormalized released bridge influence after spatial coarse-graining**, or an alternative endpoint covariance comparison. We have not checked literature priority or claimed an independently refereed theorem.

Sources: Lüscher physical transfer https://bib-pubdb1.desy.de/record/396349 ; Dobrushin comparison expansion https://arxiv.org/abs/1308.4117 ; Bessel log concavity https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4B0B426A0395CFF83D07657E126CA997/S000497271000002Xa.pdf/turan_type_inequalities_for_modified_bessel_functions.pdf .


## Sharper constants

Use $\ell=\lceil4b\rceil$ instead. Concavity of $\operatorname{asinh}$ gives $b\operatorname{asinh}(3/(2b))\ge\operatorname{asinh}(3/2)>\log 3$. Hence $x^\ell<1/81$, and summing the character bound gives $\|k_\ell-1\|_\infty\le26002/512000<0.051$.

For clarity, the TV influence may be bounded by **half** the sum of log oscillations of the shared factors. In the interpolation between the two one-site conditionals, differentiating an event probability gives $\operatorname{Cov}(1_A,g)$, of absolute value at most $\operatorname{osc}(g)/4$ by Cauchy–Schwarz and the range bound on variance. The oscillation of the log-weight difference $g$ is at most twice the sum of the factor log oscillations. The row bound is therefore at most $\log(1051/949)+88u\ell \le 102/949+440ub<1/4$ for $u\le1/(3200b)$. Apply the same correlation and spectral argument with this $\ell$.

## Open equal-coupling question

The bare spatial exposure of a time chunk scales as $u\ell$, of order $b^2$ at equal coupling. A smaller conservative constant in this proof does not remove that scaling. To use the approach for the fixed physical isotropic target, one would need a bound after jointly releasing spatial blocks, or a comparison weighted by the actual stationary endpoint law that controls rare collective states. No such tuned comparison is proved here. See the [official Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) for the separate continuum and all-groups requirements.
