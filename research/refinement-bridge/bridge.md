# A second-innovation certificate for widening at fixed physical time

**Status:** exact conditional bridge for a reversible positive transfer and a concrete Wilson test target. No claimed Wilson fourth-lag bound, mass gap, or proof of the continuum limit. This differs from treating the one-step plaquette form as invariant and from reconstructing a continuum gap from finitely many fixed cutoff data.

Let P be the normalized stationary Wilson transfer, a positive self-adjoint contraction, and let f be a nonzero centered plaquette smearing on the actual slice law. For the proof scale normalize f to norm one. In its positive spectral measure set s = 1 - lambda^2, with lambda in [0,1]. Let d = integral s and e = integral s^2. For n positive integer, let D_n = integral [1 - (1-s)^n], the actual relative transfer defect at time 2 n a.

For 0 <= s <= 1, (1-s)^n <= 1/(1+n s). Therefore D_n >= integral n s/(1+n s). By Cauchy–Schwarz applied to the product of sqrt[s/(1+n s)] and sqrt[s(1+n s)], d^2 <= (integral s/(1+n s))(d+n e). Consequently

    D_n >= n d^2/(d+n e) = 1 / [1/(n d) + e/d^2]          (d > 0).

This compares a fixed initial vector against itself, with no invariance of the test subspace. If n = ceil(t/(2a)), n d >= c > 0 and e <= K d^2 uniformly in volume/cutoff/packet family, then D_n >= 1/(c^-1+K) at sampled durations tending to t. More generally, those two bounds can be replaced by a uniform positive lower bound on the displayed computable quotient itself.

## Concrete Wilson slot and why it is missing

For unnormalized f, put C_j = inner(f,P^j f) (real at every j). Then

    d = (C_0 - C_2)/C_0
    e = (C_0 - 2 C_2 + C_4)/C_0.

The widening estimate supplies C_0 - C_2 >= 2^-36 B^-3 ||coeff||_2^2 for the specified elementary orientation. It does not supply C_0 or the second difference. A sufficient, sharper source test is:

    C_0 <= chi(a) ||coeff||_2^2,    a B^3 chi(a) bounded,
    C_0 (C_0 - 2 C_2 + C_4) <= K (C_0 - C_2)^2,

uniformly over the stated smearing family and compatible volumes along the actual tuning. Under those hypotheses the earlier lower bound supplies n d >= c. The ratio form is homogeneous, so unknown multiplicative scalar normalization of the packet cancels; the shape and identification of its limiting state remain real obligations. Proving the second inequality requires controlling one specific *signed* connected time difference at lags 0, 2a, 4a; bounding its three terms separately by C_0 generally cannot do it. Even this success for one packet family would show physical-time contraction only for that family, not a gap on the whole excitation space. A gap route requires a common bound on a dense centered family or compatible estimates on every shifted vector (and correct phase/limit identification).

## Exact obstruction to using only the first moment

For a = 2^-B, n = floor(1/(2a)), let p = B^-3. On spectral variable s put mass p at 1/2 and mass 1-p at a^2. Then d >= p/2, yet D_n <= p+n a^2 tends to zero at fixed physical duration. The second innovation satisfies e >= p/4, so e/d^2 diverges. Put all the mass instead at the same mean d: the one-step defect is identical while D_n >= n d/(1+n d) tends to one. Both models can be realized on actual finite positive reversible transfers, without any extra vacuum: take independent fair two-state factors with positive nontrivial eigenvalues sqrt(1-s), and put the desired squared weights on their orthonormal centered coordinate signs. The spectra depend on a. This exact obstruction is not a Wilson counterexample; it shows why the coefficient-floor estimate alone does not get stronger with refinement.

Executed exact rational regressions for the inequality and both moment-matched controls via Check.py. Floating numbers in the console output are for display only. No simulation of SU(2) is implied.
