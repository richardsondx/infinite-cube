# Find a common phase without picking a phase label first

**Result:** a sufficient test of simultaneous constraints from central phase moments, and a shortcut that can use only marginal moments when their margins are large enough. It does not furnish the actual Wilson moment enclosures, and a finite feasible stage is not a mass-gap claim.

The [mixed construction's ground-compression algebra](https://mgubi.org/yang-mills-informalization/manuscript/main.html) is commutative (Lemma 17.1). Write $X$ for its compact character space and $\nu$ for the mixed state's phase law. Each fixed bounded separated contrast, after compression and central centering as needed, gives a continuous function of the phase. This route does not assume that the one-point trace identifies the desired character.

## Finite joint test

Suppose the inequalities translate to $f_i(\xi)>b_i$ with each $f_i$ normalized into $[0,1]$ and $0\le b_i<1$. Form the binomial polynomial $p_i(x)=\Pr[\operatorname{Bin}(n_i,x)\ge k_i]$ with $k_i/n_i>b_i$. It is in $[0,1]$, nondecreasing, and at most $\varepsilon_i=p_i(b_i)$ on bad values. For $G=\bigcap_i\{ f_i>b_i\}$,
$$
\nu(G)\ge
\frac{\int\prod_i p_i(f_i)\,d\nu-\max_i\varepsilon_i}{1-\max_i\varepsilon_i}
$$
when the right side is positive. Thus one mixed central moment combination can show all tests hold in **the same phase**, rather than selecting a phase for each test separately. If a phase satisfies every tested inequality strictly and the measure has full support, continuity gives a positive-measure region with common strict slack. Choosing the binomial thresholds between the bad and good values and increasing degrees eventually produces a suitable joint witness, provided the requisite central moments can be enclosed.

**Adaptive shortcut after the joint test:** when each marginal expectation alone is known, each good-set mass is at least $(\int p_i(f_i)-\varepsilon_i)/(1-\varepsilon_i)$, truncated below at zero. A union bound gives a simultaneous witness if the sum of the marginal failure upper bounds is below one. This can avoid measuring **any** higher-order mixed moment when the single-test margins are strong enough. The exact controls cover both success modes and the case where each individual test passes in a different phase.

The joint central moments are ground-compression correlations, obtainable qualitatively via widely separated words in the construction. Arbitrary finite Wilson correlations, and replacing the joint moments by products of marginal means, are not inputs to the certificate. Quantified convergence and actual normalized trace enclosures remain missing. On the actual next pass, try the cheaper marginal route first; if its joint mass bound is zero, target the smallest conflicting set with the joint polynomial rather than collecting broad phase data.

## In the limit, don't let the phase change with the test

At fixed group, retain the same compact admissible phase set, a fixed strict positive mass-floor candidate for a proof route (or fixed negative margins at decreasing thresholds for a disproof of one construction), and a fixed nontriviality requirement. If every finite set of the corresponding **closed** conditions has a common phase there, compactness gives one phase satisfying all of them. Finite positive-mass certificates can establish this finite-intersection premise. Approximating a non-strict inequality by a sequence of rational relaxed inequalities is allowed only if all of those are included in the same nested family. Finding a phase for each single lag or for each single threshold independently does not suffice. Applying this to Clay still requires the actual physical dense family, same-theory existence/identification, and each compact simple group on the proof side. Showing a gapless phase alone does not negate Clay's existence of a gapped theory.

```sh
python research/common-phase/check.py --control
python research/common-phase/check.py --manifest phase-moments.json
```

Manifest kind: `externally-enclosed-joint-phase-moments`; `criteria` entries give rational `threshold` and integer `degree` and `cut` (binomial parameters). `moments` contains triples `[multi_index, lower, upper]` for exact enclosures of the corresponding products of phase values. The checker expands binomial polynomials with rational arithmetic, reports the joint and marginal routes separately, and never treats absent moments as zero.
