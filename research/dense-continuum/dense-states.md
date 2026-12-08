# Dense states: what must be covered above the vacuum

**Verdict:** finite- and continuum-density specifications and an exact obstruction to one proposed uniform estimate. Neither an interacting continuum construction nor a common physical-lag bound has been established.

## A predeclared exhaustive dictionary

### Finite Wilson regulator (proved density)

For a fixed finite 4D lattice with compact gauge group $G$, use a countable set of matrix coefficients of all irreducible unitary representations of $G$ (or the coordinate polynomials in matrix entries and their conjugates of a faithful finite-dimensional unitary representation). Enumerate rational-complex polynomials in those coordinates at each finite set of links. Project each to a gauge-invariant local function by Haar averaging at every vertex it meets. Include the constant label, arity, orientation, support, representation cutoffs, product, and all integer positive-time translations. Handle the neutral sector, if intended, by averaging over the entire spatial center-action group; record that as a different dictionary from the full periodic physical sector. A fixed torus is not the continuum, and a neutral torus restriction is not a proof about every continuum excitation.

For SU(2) the matrix-entry-and-conjugate coordinates are the four real quaternion coordinates; for SU(3) one can use the entries of the faithful fundamental representation. Uniform polynomial density follows from Stone–Weierstrass on the compact link configuration space. Contractivity of Haar averaging in the uniform norm transfers uniform approximation to gauge-invariant functions. Thus the span is dense in $L^2$ of the finite slice ground-state law $\pi$. This does not require picking Wilson loops believed to interpolate particular states or invoking a completeness result for just a handful of loop shapes. In the ground-state transfer picture, multiplication applied to the vacuum is $f\mapsto f$ in (L^2$\pi$), and transfer is a contraction, so adding finite positive-time patterns does not spoil density. In the equivalent stationary OS representation, conditional expectation of a bounded positive-time word onto the reflecting slice yields its vector via the Markov property; time-labelled words give a way to transport the dictionary and test temporal combinations, not an automatic continuum identification. Subtract the ground-state expectation *after* applying the regulator's correct vacuum selection. Replacing it with the periodic thermal mean changes the identification.

### Selected continuum (density conditional on reconstruction and dictionary identification)

1. State the chosen gauge-invariant local field generators and required field labels in the selected admissible continuum theory. Use all generators of this reconstructed vacuum sector, not just the trace or plaquette label. For a reconstruction with real Wightman generators, take adjoints and rational-complex finite linear combinations as well. If the reconstruction uses uncountably many tags, a countable generator reduction or totality needs separate proof.
2. For each word length and tag list, exhaust the actual allowed open domain of Euclidean test supports by countably many compact rational boxes $K$ strictly in that domain. In an ordered-positive-time OS construction this means keeping the first time positive and the ordered time separations positive. Use all finite rational-complex sums of smooth rational translates/dilates of fixed bumps supported in boxes, or any fixed countable Frechet-dense dictionary of compactly supported smooth test functions on an exhaustion of that domain. Explicit density of the former follows by first mollifying a test function at rational radius while keeping its support inside the domain and then approximating the convolution in every finitely specified derivative supremum norm by rational Riemann sums. One needs dense test functions on the domain actually used; don't delete an allowed coincident-time subspace by fiat. Allow joint multi-insertion test functions and all word lengths. Enumerate by increasing support, degree, arity, and denominator complexity. Rational positive-time translations can be included and their sufficient closure follows from strong continuity; the translation length used in the gap certificate is kept fixed in physical units.
3. Distributional continuity of the reconstructed inner products on those test-function spaces makes the coordinate-to-vector maps continuous. If necessary, first verify that compact positive-time tests are dense in the full reconstruction test space: in an ordered Schwartz chamber one cuts off large arguments and approaches the boundary using smooth cutoffs, with vanishing jets at chamber edges needed to control derivatives of cutoffs. If the reconstruction does not supply this, retain the full permitted Schwartz spaces and choose countable dense subsets in their topology instead. The OS positive-time quotient and completion (or an independently verified Wightman cyclicity/density statement) then give density of these enumerated vectors in that reconstructed Hilbert space. The bounded orthogonal projection $Q=I-|\Omega\rangle\langle\Omega|$ maps a dense span to a dense span in $\Omega^\perp$.
4. For each continuum word label $j$, prescribe a gauge-invariant regulator representative $F^{a,L}_j$ at a matched physical word, including its smearing, renormalization/mixing, and time shifts. A polynomial dictionary dense at every regulator does **not** give these matches, convergence of norms or matrix elements, continuum cyclicity, or compatibility with the selected phase. Those are separate logged proof obligations. Finite stationarity is not thermal periodicity, and phase averages are not automatically selected Gram matrices.

[Osterwalder–Schrader I](https://doi.org/10.1007/BF01645738) and [II](https://doi.org/10.1007/BF01608978) provide the setting; this is a use of their applicable reconstruction hypotheses, not a derivation of Yang–Mills reconstruction from reflection positivity alone.

## What one common Gram bound proves (exact)

For the first $N$ matched centered vectors put $G_N=(\langle v_i,v_j\rangle)$, $A_N=(\langle v_i,e^{-\tau H}v_j\rangle)$. Use the same **fixed positive physical** $\tau$ and a common $q<1$ for every $N$; $q$ may depend on the gauge group but not on the word list. Require
$$
                 A_N\preceq qG_N.
$$
This is a statement on all linear combinations, not a table of individual diagonal bounds. It accommodates linear dependence without inverting $G_N$: if the vectors genuinely come from a positive contraction then $0\preceq A_N\preceq G_N$ and every null vector of $G_N$ is automatically a null direction of $A_N$. By density and boundedness the inequality holds on $\Omega^\perp$. The spectral theorem excludes $[0,-\log q/\tau)$ from the spectrum there (unique vacuum when interpreted in the full Hilbert space); if $\Omega^\perp\ne\{0\}$, this gives a positive finite excitation threshold without claiming an isolated single-particle eigenvalue. No Lorentz covariance hypothesis is needed for this spectral argument itself; covariance and nontriviality are still part of the construction.

A quantifier-preserving cutoff handoff is: check increasing prefixes with $N(a,L)$ eventually containing each fixed prefix along the **required ordered limits**, and carry the same $\tau$, $q$ through all; report errors by prefix, not as a fit on a joint limit. For each fixed prefix it is enough to have cutoff inequalities up to an absolute matrix error tending to zero on that prefix, since limits of positive semidefinite matrices are positive semidefinite. No uniform smallest Gram eigenvalue in $N$ is needed for this passage. To certify at a finite stage despite numerical/cutoff error, use a more stringent nominal certificate $\widehat A\preceq(q-\eta)\widehat G$ and deterministic relative errors
$$
  -\epsilon_G\widehat G\preceq G-\widehat G\preceq\epsilon_G\widehat G,\qquad
  -\epsilon_A\widehat G\preceq A-\widehat A\preceq\epsilon_A\widehat G.
$$
If $\eta\ge\epsilon_A+q\epsilon_G$, then $qG-A\succeq0$ by direct addition. This is an independently checkable residual budget after proving any exact null relations, rather than assuming a floating loss near a null state is harmless. With absolute errors one may instead demand the nominal margin dominate those errors in the support, or use the fixed-prefix limit approach. Statistical confidence intervals are not deterministic certified error estimates.

**Two adversarial controls.** First, $G=I_2$ and $A=\frac12\begin{pmatrix}1&r\\ r&1\end{pmatrix}$, $0\le r<1$. Both listed vectors contract by $1/2$, yet the symmetric combination contracts by $(1+r)/2\to1$, although these are genuine positive contractions. Second, even individual positive rates on every prefix give no common mass: $H e_j=j^{-1}e_j$ on $\ell^2$ is positive with no excited zero eigenvector; $q_N=e^{-\tau/N}<1$ for each finite prefix tends to 1. Conversely, a single small-energy witness must survive in the selected continuum space, and showing one selected theory is gapless does not disprove existence of every possible valid gapped realization for that group.

## New exact obstruction: the short-time certificate is not a dense-family certificate

The earlier second-innovation inequality remains valid for its intended packet classes. But the *uniform premise* $e/d^2\le K$ cannot apply to all normalized linear combinations of a dense family at small $a$, even for a genuinely gapped unbounded Hamiltonian. Let $s=1-e^{-2aH}$ on $\Omega^\perp$, with spectral endpoints $0<l\le h\le1$. For a unit vector write $d=\langle s\rangle$, $e=\langle s^2\rangle$. Since $(s-l)(s-h)\le0$,
$$
   \sup_{v:\|v\|=1}\frac{e}{d^2}
    = \max_{l\le d\le h}\frac{(l+h)d-lh}{d^2}
    =\frac{(l+h)^2}{4lh}.
$$
For the reverse inequality, choose unit vectors in disjoint spectral neighborhoods of the endpoints and mix squared weights $h/(h+l)$, $l/(h+l)$, then send the band widths to zero. The common $d$ becomes $2lh/(l+h)$. Approximating the vectors from a dense family preserves these quotients at fixed $a$, by boundedness of $s$ and $d>0$. When $H$ is unbounded above and its gap is $m>0$, $h=1$, $l=1-e^{-2am}$; the necessary $K$ diverges as $1/(8am)$. Multiplying the dense family by fixed injective heat damping $e^{-\sigma H}$ does not help: its image span remains dense. A genuine spectral cutoff on the packet family is different, but its complement must then be controlled separately.

An exact gapped transfer control makes the failure explicit. Set $a=2^{-j}$; multiply two independent fair bits whose centered eigenvalues under one step are $1-a$ and $1/2$. The unphysical update interpretation is not used: define the control's Hamiltonian by $-a^{-1}\log P$. The true first excitation energy is (-a^{-1}log$1-a$ge1), with constant unique vacuum. For the two bit signs use the endpoint mixture above, $l=2a-a^2$, $h=3/4$, and $n=1/(2a)$ so duration is 1. Its true fixed-time defect is at least $1-e^{-1}$. The lower certificate from the short-time two moments, $n d^2/(d+n e)$, tends to zero. An exact rational implementation (copy into standard Python) checks the failure without constructing long powers:

```python
from fractions import Fraction as F
for j in (4, 8, 12, 16):
    a = F(1, 2**j)
    n = 1 / (2*a)
    l, h = 2*a-a*a, F(3, 4)
    d, e = 2*l*h/(l+h), l*h
    short_time_certificate = n*d*d/(d+n*e)
    assert e/(d*d) == (l+h)**2/(4*l*h)
    assert short_time_certificate <= 2**(4-j)
    print(j, float(short_time_certificate))
```

Outputs: (0.371994, 0.039911, 0.002597, 0.000163), while the actual defect is bounded away from zero throughout. This is a proof-tool counterexample, not a Wilson counterexample. A common direct physical-lag matrix, a controlled operator spectral partition, or frequency-local certificate with its complement rigorously bounded remains meaningful. A single uniform second-innovation ratio on the full dense dictionary is not.

## Execution order

- Condition the finite code on two distinct dictionary names: full invariant torus and center-neutral torus. Start enumerating finite polynomials with exact gauge projection and check constant, adjoint, product, support, and closure tests. Under SU(2) already start with disjoint single/multi-plaquette words and ordered shifts; reserve sectors and representations in metadata.
- On exact controls, check $G\succeq A\succeq0$ and common-$q$ PSD. Use the controls above to make sure the checker refuses a diagonal-only certificate, does not treat any finite $q_N<1$ as a uniform result, and doesn't overstate the two-moment bound.
- In actual Wilson data, use mixed-start/lag diagnostics only to propose candidate packets. Next compute rigorous fixed-duration, nonperiodic selected/ground-state Gram enclosures on prefixes; retain positive/negative margins rather than clamp them.
- The final gate is still a common bound on the actual matched selected continuum dictionary, plus the construction, convergence, identification and nontriviality obligations. See the [official statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
