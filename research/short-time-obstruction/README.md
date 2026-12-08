# Why fixed-depth short-time tests cannot certify a physical gap

**Answer:** not by itself. This pass rejects an implication, not Yang–Mills. The previous pass established a Wilson-specific lower bound of order \((1+2\beta_t+4\beta_s)^{-3}\) on a transfer defect relative to the coefficient norm of elementary plaquette smears. This new pass asks whether closing the equal-time norm comparison and checking a fixed number of cutoff-time moments would finish the argument. The answer is no, even with exact agreement of all those correlation forms.

**Predeclared test.** Keep the infinite spatial grid and the same smears. Demand (i) exactly the same static norm and first \(N\) transfer moments for every spatial smearing and pair of smearings; (ii) the same logarithmically weakening lower bound on their normalized one-step defect; (iii) opposite physical gaps after refinement. The models must be positive transfers, and each must have a separate unique vacuum without relying on any outer wall.

## Exact graded witness: two transfers with identical cutoff moments

Fix \(N\ge1\). On the spatial lattice \(a\mathbb Z^3\) write the Fourier Brillouin zone as \(B_a=(-\pi/a,\pi/a]^3\). For mass parameter \(s\in\{0,m\}\), \(m>0\), take a vacuum direct summand and \(N+2\) one-particle branches. On the first branch,
\[
\omega_{a,s}(k)=\sqrt{s^2+4a^{-2}\sum_{i=1}^3\sin^2(ak_i/2)},\qquad
t_s(k)=e^{-a\omega_{a,s}(k)}.
\]
The remaining \(N+1\) branches are positive transfer eigenvalues \(0<r_0<\cdots<r_N<1\), fixed in lattice units, hence their energies \(-a^{-1}\log r_j\) diverge. The vacuum has transfer 1. There is no additional normalizable zero vector at \(s=0\): the zero set of the dispersion is a single Fourier point of measure zero.

Let \(\delta=(1+\log(1/a))^{-3}\) for sufficiently small \(a>0\). Let \(V_{nj}=r_j^n\) for \(0\le n,j\le N\). Define injection \(J_s\) of the Fourier test space by taking amplitudes \(\sqrt{1-\delta}\,f(k)\) on the low branch and \(\sqrt{w_{s,j}(k)}\,f(k)\) on the high branches. For \(s=0\), use \(w_{0,j}=\delta/(N+1)\). For \(s=m\), use
\[
w_{m,j}(k)=\frac{\delta}{N+1}+[V^{-1}d(k)]_j,\qquad
d_n(k)=(1-\delta)(t_0(k)^n-t_m(k)^n).
\]
The Vandermonde matrix is invertible. The difference \(|\omega_{a,m}-\omega_{a,0}|\le m\) gives \(|d_n(k)|\le na m\), uniformly in momentum and volume. Hence all weights are positive for small \(a\), since the correction is \(O_N(a)\) and \(a=o(\delta)\). The row \(n=0\) says the weights sum exactly to \(\delta\).

The two embeddings are isometries. For all normalized or unnormalized smearings \(f,g\) and \(0\le n\le N\), the complete correlation forms satisfy the exact identity
\[
\langle J_m f,T_m^nJ_mg\rangle
=\langle J_0 f,T_0^nJ_0g\rangle.
\]
This follows pointwise from the linear system. The defect \(I-T_s\) on either trial family has lower bound \(\delta(1-r_N)\|f\|^2\). There is no susceptibility loss at all. This also works for \(I-T_s^2\) with a comparable bound; matching that moment just needs \(N\ge2\).

At positive physical time \(\tau\), take \(n=\lfloor\tau/a\rfloor\). On fixed finite momentum supports the high contribution is at most \(\delta r_N^n\|f\|\|g\|\), while the low branch converges to the multiplier \(e^{-\tau\sqrt{s^2+|k|^2}}\). The limiting physical gaps are therefore \(0\) and \(m\), respectively. The massless model has genuinely positive energies in every interval above zero. No chart boundary or finite-volume artifact produced the difference.

**What this falsifies:** a fixed number of exact short-time correlations plus a volume-independent logarithmic defect and perfect equal-time normalization suffice for a physical gap. A vanishing amount of high-energy spectral weight can account for the entire certified microscopic defect. This is a construction on positive model transfers, not a counterexample on Wilson Yang–Mills, not a claim about every possible short-time estimate, and not a barrier to a genuinely uniform bound on an invariant or dense full state space.

## Better next move on actual Wilson transfer

No more extrapolation of the differential-looking short-time bound alone. Test a fixed physical \(\tau\), so the number of steps grows as the mesh shrinks. Keep track of both the unshifted norm and a time-filtered norm. For centered local states use positive physical \(\sigma\) and compare the Gram forms at \(2\sigma+\tau\) and \(2\sigma\):
\[
G_{2\sigma+\tau}\preceq q G_{2\sigma},\quad q<1.
\]
After the correct limits, on a dense centered family this is equivalent to the fixed-physical-time gap test. In fact it is the ordinary semigroup inequality restricted to \(e^{-\sigma H}\) applied to the dense family; the bounded injective filter has dense range even on the centered subspace. Both sides refer to the actual selected vacuum, not just lattice correlation fits. For the attempted disproof direction, a transferred family with normalized ratios approaching 1 and the vacuum removed excludes a gap for that representation, not every other admissible construction.

**Control of the original inference.** If one instead has \(I-T_a^2\ge c a I\) on an invariant centered sector for some fixed \(c>0\), iteration does give a uniform positive bound at physical time. We do not have that assertion on a dense or invariant Wilson sector. The coefficient estimate from the previous pass concerns the non-invariant trial family alone, so its apparently stronger size than \(a\) does not imply this.

Reproduction: check.py uses exact rational transfer branches at several rational momenta to verify all identities and positivity, then Decimal arithmetic for physical-time diagnostics. It is an arithmetic calibration of the same construction, not a Wilson sample. The relativistic dispersions above yield the analytic result. [Classical truncated moment problem background](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf#page=1); [Clay problem](https://www.claymath.org/millennium/yang-mills-the-maths-gap/).
