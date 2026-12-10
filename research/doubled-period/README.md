# Forge 50: an all-state certificate at one finite spatial box
50 directly executed probes: 21 actual connected compact Wilson calculations,
19 initial exact controls, six Gaussian scope controls (analytic inequalities
with numerical illustrations), three signed-interpolation controls and one
additional adversarial spectral control. They are not 50 new theorems or
50 tuned continuum runs. The compact calculation is on two spatial squares,
not on a fixed physical-size refining box.

Run `python probes.py` (standard library). This regenerates the ordered
ledger. Numerical decimals in the ledger display exact rational inequalities
in the engine, not rigorous decimal endpoints. This archive does not change
the Infinite Cube repository or any schedule.

## A. One finite-volume proof target, with no state enumeration

Write A=T^n for the positive physical (gauge-invariant) Wilson transfer
across n time steps, trace class at finite mesh and finite volume. Its
eigenvalues are alpha0>=alpha1>=...>=0, with alpha0>0. Define
P=Tr(A²)/(Tr A)², the purity of A/Tr A. Using the same Wilson action,
normalization and physical projection, this is Z(2n)/Z(n)². The scalar
normalization of T cancels. This uses the physical gauge projection in
the time closure, not the trace on an unprojected link Hilbert space.
See [Lüscher](https://bib-pubdb1.desy.de/record/396349) on the positive transfer.

**Sharp sufficient criterion.** If P>(1+q²)/(1+q)² for q in (0,1), then
alpha1/alpha0<q. Proof: let r=alpha1/alpha0. Make the normalized spectrum
a probability vector p. Its largest entry p0≤1/(1+r); hence it is majorized
by (1/(1+r),r/(1+r),0,...): the first partial sum is bounded and all
later sums are bounded by one. Convexity of the square (or summing
p_i²≤p_i p0 for the tail and maximizing with the first two constrained
entries) gives P≤(1+r²)/(1+r)². The right-hand side decreases with r
in [0,1]. The bound is attained with only two nonzero eigenvalues.
For a direct elementary proof of the majorization step: if p0≤1/2 then
P≤p0≤1/2. Otherwise sum_{i>0} p_i²≤(1-p0)² and
p0²+(1-p0)² increases for p0≥1/2. The same proof works for infinite
trace-class spectra. The threshold is sufficiency only: many good
excitations can reduce purity even when there are no soft ones. Failure,
including an interval straddling the threshold, does not certify gaplessness.

At time t=na this proves norm contraction <q on the orthogonal complement
of the vacuum eigenvector, squared-norm contraction <q², and a physical
gap at least -log(q)/t. No trial span or density assumption is needed for
that finite box. For example, lower P>5/9 implies r<1/2. This does not prove
anything automatically for a different volume, a finer box, or the Clay
continuum theory. The sharp spectral inequality uses elementary known
majorization; no priority claim is made.

## B. A bounded estimator on the actual periodic midpoint law

Take n even and let k(x,y) be the real symmetric nonnegative physical
kernel of T^(n/2) on gauge-orbit slices with pushforward Haar as base.
The physical Wilson kernel comes from averaging the positive link kernel
over slice gauge transformations. Zero diagonal sets, if any, may be
ignored under the diagonal law. Then for periodic time n the slice law is
nu(x)=k²_operator(x,x)/Z(n). Condition on this slice and look halfway
around the cylinder. The physical midpoint density is
pi_x(z)=k(x,z)² / k²_operator(x,x). This follows by multiplying the
two half-cylinder kernels, with the same gauge matching at both ends.

Let X,Y be independent from nu. Their midpoint-law Hellinger affinity is
B(X,Y)=integral sqrt(pi_X pi_Y) = k²_operator(X,Y) /
sqrt(k²_operator(X,X) k²_operator(Y,Y)).
Gluing the two n cylinders gives the exact identity P=E[B(X,Y)²].
This number is between zero and one; no exponentially large raw
reweighting factor is needed in this representation. In particular a
certified mean Hellinger deficit E[1-B]≤d implies P≥(1-d)². A pointwise
bound over all boundary configurations is not required. For one
half-retention certificate suffice d<1-sqrt(5)/3.

An alternate localization follows from the joint law
J(x,z)=nu(x)pi_x(z)=k(x,z)²/Z(n), with both marginals nu. The normalized kernel
Xi=k/sqrt(Z(n)) has Hilbert-Schmidt norm one and squared operator norm
alpha0/Z(n). Its overlap with the unit product sqrt(nu)⊗sqrt(nu) is
the affinity between J and nu⊗nu. Jensen under J gives squared affinity
>=exp[-I(X;Z)], where I is their mutual information. Hence
alpha1/alpha0≤exp(I)-1 by bounding all excited weights by the weight
outside the vacuum. On a chosen measurable orbit representation,
the mutual information chain rule gives a sum of local conditional
information terms. This is an alternate sufficient proof input; we
have no such certified small joint information budget on tuned boxes.
Applying the bound to a restricted set of midpoint marks would
underestimate information and is not valid here.

## C. Signed interpolation: one reference and one physically matched error

For an action S_u interpolating on the same geometry via parameter u,
    d/du log P = - E_(2n,u)[dS_u/du] + 2 E_(n,u)[dS_u/du].
Any multiplicative normalization proportional to the number of time
steps cancels. For a homogeneous spatial plaquette coupling the expression
is 2n times the difference in spatial action per slice between the two
periods, with the shorter period first. This is a signed expectation
difference, not a bound by the two absolute extensive actions. A proven
uniform bound on its integrated negative part, along with an anchor,
can prove the same fixed-volume contraction. No positivity argument fixes
its sign. Different physical gauge sectors or independently tuned
couplings in the two periods break the identity.

Independent gapped systems already give P(R,t) decreasing exponentially
in the number of copies at fixed t. So this is a useful *fixed-box*
route and not the proposed volume-uniform proof. A second mathematical
argument must carry control to growing volumes, for instance after
localizing estimates and proving they glue without sharing a hidden
slow sector. The global purity failure does not mean all-state contraction
failed.

## D. Actual connected SU(2) compact verification

Suppress the degree-two vertices of two open adjacent squares to a theta
graph with paths of lengths 1,3,3. For electric convolution, expansion
in irreducible SU(2) representations gives one invariant theta network
per admissible triple (i,j,k), with triangle and parity conditions.
Degree-two nodes force equal labels; at the two degree-three nodes the
invariant intertwiner space is 1D for an admissible triple. The eigenvalue
is r_i r_j^3 r_k^3 with r_l=I_(l+1)(beta_t)/I_1(beta_t).
Here r_l is decreasing in l: integration by parts for the density
exp(beta x)(1-x²)^(nu-1/2) shows I_(nu+1)/I_nu=E[x]<1 for positive beta.
The largest nontrivial electric eigenvalue is r_1^4: at least two path
labels must be nonzero, the two shortest paths have total length four,
and (1,1,0) is admissible.

The Wilson transfer T=M E M has the same nonzero eigenvalues as
E^(1/2) M² E^(1/2), which is dominated by E since M²≤I. This gives an
ordered eigenvalue bound for every excited state. For the vacuum, the
constant trial gives L=(e^(-beta_s) 2 I_1(beta_s)/beta_s)^2: the two
plaquette variables P,Q after tree gauge are independent Haar under
the integration defining this trial. A better **certified** trial is
1+c(chi_1(P)+chi_1(Q))+d chi_1(PQ), c,d≥0 rational, where PQ is the
six-edge outer loop with compatible orientation. The electric modes
are 1,r_1^4,r_1^4,r_1^6. The Haar basis is orthogonal (distinct network
labels) and each normalized character has norm one. The M² weight
factors into independent tilted plaquettes. Orthogonality, character
multiplication chi_1²=1+chi_2, and the central convolution identity
E chi_l(PQ)=(E chi_l(P))(E chi_l(Q))/(l+1) yield the Gram matrix
in the implementation. Float only proposes c,d; exact rational lower
endpoints certify their Rayleigh quotient. Testing gives r≤0.720
at isotropic beta=2 and r≤0.919 at beta=2.1 (decimal upper bounds).
The bisection pinpoints where **this sufficient comparison** stops
certifying, between sampled beta endpoints 2.136328125 and 2.13671875;
it does not assert loss of the true gap or global monotonicity.

For the trace tail, min-max bounds the full ordered compact spectrum by
the full ordered electric spectrum. Truncate triples with each label≤m.
For the omitted tail relax admissibility and sum the three geometric
tail rectangles separately, using I_(nu+1)/I_nu<=beta/(2(nu+1))
from the positive series termwise. Bound Bessel and exponential tails
by the first omitted term and a decreasing ratio. Then
Z(n)/lambda0^n≤1+sum_{electric nonvac}(mu/L)^n, and
Z(2n)/lambda0^(2n)≥1. At beta=2 and n=8 this gives P>0.7635
on the actual connected two-square Wilson model (all physical states).
This uses the *same* electric comparison and is not independently
stronger than it. It calibrates the doubled-period threshold and
tests the effect of controlling all omitted electric labels, not just a
finite measured span. It does not scale to weak coupling: the estimate's
vacuum lower bound is too small compared with the top excited electric
eigenvalue. Adding more labels cannot fix that comparison.

## E. What exactly remains missing

For some t and fixed physical R the missing bound can now be written
as liminf_(a->0) P(R,a,t) >= (1+q²)/(1+q)² + delta with delta>0,
where both periodic lattices are actual tuned Wilson boxes with the same
spatial geometry and coupling, and their time lengths approach t and 2t.
A Hellinger certificate or a signed-interpolation bound would suffice.
We did not prove either along that trajectory. Passing this gate would
prove an all-state finite-physical-box energy floor, not its survival
under volume growth, same-vacuum continuum identification, or the
Clay theorem for all compact simple groups.
[Clay's statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

Next: derive a **relative mean overlap bound on the full released
midpoint** or the corresponding signed action drift on a sequence of
actual tuned Wilson boxes. Any replacement with a surrogate must carry
the matched error after refining. A perfect simulator of the fixed
two-square patch cannot decide this. No background continuation or
new schedule was launched.
