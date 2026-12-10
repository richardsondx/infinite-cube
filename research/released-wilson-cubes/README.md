# Released Wilson cubes: exact fixed-complex weak-coupling spectrum

Scope: open contractible spatial grids, actual SU(2) Wilson transfer, isotropic coupling, limit beta -> infinity at **fixed** spatial grid. Time remains a discrete transfer direction. This is not the simultaneous continuum limit; no Clay passage is claimed. Calculation below is a mathematical derivation, not independently peer reviewed or Lean-verified. `check.py` checks the incidence spectrum and low-dimensional normalizations; it does not verify the analytic limit or run Monte Carlo.

## 1. Transfer and coordinates

Let the oriented graph of the spatial cube have V vertices and E links. Use
the Wilson weight exp(-beta sum_p (1 - Re tr U_p / 2)).
The normalized one-link electric convolution probability on SU(2) has density
w_beta(g) = exp[-beta(1-Re tr g/2)]/Z_beta with respect to normalized Haar.
In temporal gauge the symmetric transfer is T_beta=M_beta Q_beta M_beta, where
Q_beta is the product of these independent link convolutions, and M_beta
multiplies by exp[-(beta/2) sum_p (1-Re tr U_p/2)]. The physical transfer is
its restriction to local gauge invariants (the temporal gauge projection
acts as identity there). A scalar normalization of the transfer has no effect
on eigenvalue ratios. See [Lüscher](https://bib-pubdb1.desy.de/record/396349).

Fix a rooted maximal tree. The m=E-V+1 chord matrices give Haar-product
coordinates on the tree gauge slice, with residual simultaneous conjugation.
The product Haar disintegration follows by successively changing variables
along the tree by Haar translations, then translating the chord matrices.
Every spatial plaquette is retained, including those that touch the shared
links. Flat plaquettes force the trivial connection modulo gauge: all
edge loops of the full cubical box are products of elementary face loops
up to conjugation, since its two-skeleton is simply connected. Thus the sole
zero of the spatial action on the tree slice is all chord matrices I.

Let J map unit-speed angle tangent vectors on the links to tree-slice chord
tangents (the signed cycle-sum map); tensor all real matrices with I_3 for
the three color components. Kernel J is the gradient subspace, since zero
period along all fundamental cycles means a link field is an exact gradient.
Let D send chord tangents to signed plaquette curls. The full curl d1=DJ.
J is onto because chord injections span the slice. A=JJ^T>0 and
J^T A^(-1/2) identifies this m-dimensional space isometrically with the
orthogonal complement of gradients. D has full column rank: closed real
one-cochains on the cube are exact. The Wilson action in the chord
coordinate x=√beta log(U) tends to 1/2 ||Dx||²; the local convention is
1-Re tr(exp X)/2=1-cos|X|=|X|²/2+O(|X|^4).

## 2. Norm limit of the *actual* transfer for each fixed cube

Here are the details needed to pass the tangent expansion to eigenvalues.
Use principal logarithms almost everywhere, extend the scaled chart
operators by zero on L² of the whole Euclidean space, and transfer measures
unitarily by the square root of the scaled Haar density. The scaling
indices run over the fixed number m of chord matrices.

In sampling Q_beta starting from a tree-gauged input, sample all link
increments independently, then restore tree gauge. Conditional on the tree
increments, each output chord results from its independent chord increment
by deterministic left and right group translations. Its Haar density is the
same translated w_beta; hence the joint chord output density is bounded by
(C beta^(3/2))^m for beta≥1. This uses Z_beta ≥ c beta^(-3/2), by integration
on an identity ball of radius beta^(-1/2). The two square roots of the chart
Haar Jacobians each contribute a bound O(beta^(-3m/4)), so the Euclidean
kernel is bounded by a constant depending on the fixed graph.

For fixed scaled input and output coordinates, the scaled tree increments
have limiting independent N(0,I_3) laws: the radial density factor is
locally asymptotic to its Euclidean value, and 1-cos u ≥ 2u²/pi² on [0,pi].
On bounded scaled tree increments, the translated output chord kernel
converges uniformly to the independently translated normal kernel, by
smoothness of finite group products and their derivative J. The Gaussian
tail of the scaled tree increments, with the uniform bound on the scaled
chord densities, lets the bounded set grow to all of Euclidean space.
Consequently the convolution kernel converges pointwise to convolution
with centered covariance A (each with I_3). Factors of the Haar density
constant cancel in the unitary chart; the resulting Gaussian has integral
one in the output variable.

The spatial action has a positive definite Hessian at its only zero, and is
bounded below by a positive constant outside any fixed neighborhood.
On the principal log chart it is therefore bounded below by c||log U||²
with c>0 depending on the fixed graph: outside the neighborhood the norm
of the principal logarithm is bounded by pi sqrt(m), even across the cut.
The M factors thus dominate the full chart kernel by C exp[-c'(|x|²+|y|²)].
Dominated convergence gives Hilbert-Schmidt (hence operator norm)
convergence. Conjugation is simultaneous rotation in the color components,
the charts intertwine the action, and the fixed physical invariant
projection commutes with these kernels. The norm limit also holds on
the physical invariant subspace. This proof has **no bound uniform in m**.

## 3. Diagonalization, invariant states, and the released mode

Whiten the covariance by x=A^(1/2)z. The potential matrix becomes
A^(1/2)D^T D A^(1/2), with eigenvalues the positive eigenvalues s of d1^T d1
(by the isometry in section 1). For each spatial mode and each color
component the kernel is proportional to
exp[-(z-z')²/2 -(s/4)(z²+z'²)].
Its Hermite ratio is r(s)=(s+2-√(s(s+4)))/2=exp[-2 asinh(√s/2)],
obtained by matching the cross-to-diagonal coefficient of Mehler's kernel:
2r/(1+r²)=2/(s+2). The ground state is invariant. All states of total
oscillator degree one are adjoint color vectors, so none is invariant.
The rotational scalar which is the sum of the three degree-two excitations
of the softest spatial oscillator is invariant. Equivalently, in the ground
state transform it is ||z_soft||² minus its stationary Gaussian mean.
All degrees ≥2 have normalized transfer eigenvalues at most r(s_min)^2.
Hence the **second physical normalized eigenvalue converges to r(s_min)^2**
on the actual fixed connected cube. The min-max principle and the operator
norm convergence above handle ground-state normalization and degeneracy.

Two adjacent spatial squares give d1 d1^T=[[4,-1],[-1,4]] on faces, so the
limiting ratio is ((5-√21)/2)^2, instead of 17-12√2 for isolated squares.
The slow mode uses both squares. Thus the rule “gluing released squares
costs no spectral margin” already fails for the actual Wilson transfer at
sufficiently large beta on a fixed two-square patch.

For an open spatial cube of N cells on each side, consider the tensor product
of one-dimensional path complexes. On each length-N path the incidence
singular values are sqrt(mu_k), mu_k=4 sin²(k pi/[2(N+1)]), k=1,...,N;
the constant vertex mode has k=0. This follows by substituting the cosine
vertex modes cos(pi k(j+1/2)/(N+1)) into the path Laplacian.
For each tensor frequency with m_active>0 active directions, the cochain
differential is wedge by the vector of square roots of the active mu_k,
up to the usual orientation signs. On spatial one-forms the gradient line
is the parallel direction; on the perpendicular m_active-1 dimensional
space the squared curl is sum_k mu_k. A positive mode therefore requires
at least two active directions. The smallest s is 2 mu_1, including in 3D
where the tangent plaquette coordinates are constrained by cube identities.
This gives the limiting gap in one-step lattice units
g_N=4 asinh(√[8 sin²(pi/(2(N+1)))]/2).
In particular N g_N -> 2√2 pi.

## 4. What this rules out, and what it does not

The fixed-N result is ordered: weak coupling first, N grows second.
It does not imply anything about the error at the tuned beta(a) when
N≈R/a. Even convergence for each fixed N allows the required beta to
grow arbitrarily fast. One can choose a diagonal beta_N forcing error o(1/N)
by the fixed-N theorem, but this says nothing about the tuned Wilson trajectory.

In the *Gaussian control*, taking N≈R/a at fixed physical side R yields
gap 2√2 pi/R in physical units, and then a gapless infinite-volume limit.
The actual interacting Wilson theory need not follow it. In fact, the
following quantitative threshold shows why trying to make that approximation
uniformly accurate is not a viable gap-proof strategy. Suppose, as a proposed
sufficient bound for the Wilson route, that the actual normalized vacuum
transfer on these boxes after floor(t/a) steps has second eigenvalue at most
q<1 uniformly as R gets arbitrarily large. Any comparison to the normalized
Gaussian transfer on a common physical Hilbert space then needs operator
norm distance at least max(0, exp[-2√2 pi t/R]-q) in the mesh limit, by
min-max on the second eigenvalue. This non-vanishing difference is also
necessary if comparison is phrased on the vacuum-free subspaces with explicit
vacuum identification. So an o(1) uniform-in-volume fixed-time comparison
to this Gaussian across *all states*, if achieved on the tuned trajectory,
would contradict that proposed Wilson bound, not prove it. Finite boxes alone
cannot determine which behavior the tuned measure realizes.

Even a common lower floor on open boxes would need identification with the
chosen continuum vacuum and an adequate generating family; Clay additionally
requires nontrivial 4D construction for every compact simple gauge group.
See [Jaffe and Witten](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

## Next eligible Wilson calculation

Do not spend the next probe tightening a uniform Gaussian fit. Select a
physical lag t and a smeared gauge-invariant bilinear made from two
field-strength marks with a parallel transporter (including the transporter's
renormalization/identification, not a bare Taylor expansion). Use the exact
slow Gaussian scalar as the reference, and recover or disprove a
**state-matched, vacuum-subtracted nonlinear correction** in that direction
on the tuned Wilson family. A single trial probes a possible soft state;
for a lower bound on *all* energies a separate analytic estimate must
also cover directions orthogonal to these probes. A failure of the trial to
survive the continuum does not certify a gap.

## 5. An explicit gauge-invariant Wilson observable for the collective mode

The limiting eigenstate is not just a formal direction in a gauge-fixed
coordinate calculation. Let v be a unit soft spatial link vector in the
orthogonal complement of gradients, chosen real, with d1^T d1 v=s_min v,
and put w=d1 v/√s_min. Choose a path from a common root to each plaquette.
For an actual compact configuration let g_p be the plaquette holonomy
conjugated to the root by its path transporter. Put V(g)=(g-g*)/2 in su(2)
with the Euclidean convention above and define
F_beta(U)=beta/s_min ||sum_p w_p V(g_p)||².
It is gauge invariant on every configuration, since every V(g_p)
transforms by the same root adjoint rotation, and every link is released.
Let phi_beta be the normalized ground state of the physical transfer. Then
psi_beta=[F_beta-<phi_beta,F_beta phi_beta>]phi_beta is exactly orthogonal
to the vacuum.

In the fixed-grid scaled chart the root transporters tend to I. Their
differential contributes nothing to V at an identity plaquette. Thus
F_beta tends pointwise to ||z_soft||² in the whitened coordinates of section
3. There is a fixed-grid bound |F_beta|≤C||x||² on the entire principal chart:
the transported word is a finite product of tree-slice chords and unit
matrices or their inverses; the telescoping inequality for products of
unitaries bounds ||g_p-I|| by a fixed multiple of ||log U||. Conjugating
does not increase the distance to I. The Gaussian kernel bound implies
|phi_beta(x)|≤C' exp(-c'||x||²) since phi_beta solves the eigenvector equation,
its norm is one and its eigenvalue is bounded below for large beta. It
also converges in L² by the operator-norm limit and the simple, isolated
Gaussian ground state, choosing nonnegative normalized ground states.
Truncation to bounded x followed by this Gaussian tail bound gives weighted
L² convergence for F_beta phi_beta, hence convergence of psi_beta in norm
to the centered degree-two soft oscillator state, which has positive norm.

It follows for the genuine Wilson state on each fixed grid that, for any
fixed number k of time steps,
<psi_beta,(T_beta/lambda0_beta)^k psi_beta>/||psi_beta||² -> r(s_min)^(2k).
This marks a gauge-invariant collective state before taking any limit.
It does not identify an interacting continuum observable when the path
lengths, k, and N diverge with refinement, nor bound its matched norm on
that trajectory. The next analytic question is whether a renormalized
version can be made to survive, and what nonlinear correction it receives.

## 6. Follow-up: fixed-box spectral formula for other compact simple groups

The fixed-box argument does not need special SU(2) identities. Let G be a
compact connected Lie group with simple Lie algebra and equip its Wilson
transfer with a faithful finite-dimensional unitary representation rho,
using the same plaquette action function
V(g)=1-Re tr(rho(g))/dim(rho) in spatial and temporal directions.
Then V≥0 with unique zero at I (each unitary eigenvalue has real part ≤1),
and its Hessian at I is the positive definite Ad-invariant inner product
||X||²=tr(d rho(X)* d rho(X))/dim(rho). Faithfulness makes the differential
injective, and the expansion of V(exp X) is ||X||²/2+O(||X||^4).
In particular no group-dependent curvature adjustment enters the isotropic
Gaussian kernel in these units. A nonfaithful plaquette representation can
have extra minima; this argument deliberately does not cover that choice.

In a fixed Ad-invariant exponential ball, rescale that inner product by
sqrt(beta). The Haar Taylor density is smooth and positive at zero; on
the complement of the ball the Wilson weight has strictly positive action
cost. The one-link density is bounded by C beta^(dim G/2). For the
chord-space kernel this gives C_graph beta^(m dim G/2), by the same
conditional tree argument. On the complement of the coordinate
neighborhood of the trivial chord configuration the M factor is exponentially
small. Hence the Hilbert-Schmidt error from compressing to that coordinate
neighborhood is at most a fixed polynomial times an exponentially small
factor, measured directly in Haar coordinates. On the neighborhood, the
scaled Haar Jacobian, fixed-tree calculation and Gaussian domination from
section 2 apply verbatim in an orthonormal Lie-algebra basis. Physical
operators commute with the simultaneous Ad action, now on dim G components.
At degree one the invariant subspace is zero because a fixed adjoint vector
would lie in the center of the simple Lie algebra. The metric supplies
an invariant scalar at degree two for the softest mode. Therefore the
second physical eigenvalue again tends to r(s_min)^2.

An exact compact observable can also be formed for this Wilson action:
replace V(g_p) in section 5 (where V denoted the Lie-algebra-valued
quaternion mark, not the action function here) by the Lie-algebra element
defined via the adjoint of d rho acting on (rho(g_p)-rho(g_p)^*)/2, with
Hilbert-Schmidt inner product Re tr(A*B)/dim(rho). Its differential at I
is identity for the Hessian metric, and it transforms by the root Ad
action. The telescoping norm bound again gives weighted L² convergence.
This extends the fixed-box benchmark across groups, **not** the
simultaneous continuum estimate for any group.

## 7. A local alternative to the transported trial, and why a bare measurement misses it

This calculation is in the fixed-box Gaussian limit proved above; the
subsequent simultaneous rescaling below is a calculation **in that
Gaussian family only**. It is useful as an exact CLI control for an
observable already defined on the compact Wilson side.

Take O_beta=beta sum_p (1-Re tr rho(U_p)/dim(rho)), centered in the
true vacuum. It uses the local plaquette action and no open transporter.
For each fixed box the same weighted-chart argument as section 5
identifies its vector in the Gaussian limit. In the whitened coordinates
its uncentered mark is (1/2) sum_j s_j ||z_j||². The Gaussian Perron
probability has independent modes with coordinate variance
1/sqrt(s_j(s_j+4)): the Mehler ground wave function is proportional to
exp[-sqrt(s_j(s_j+4)) z_j²/4]. Therefore the centered state's weight
in the scalar degree-two mode j is exactly
    w_j = (dim G/2) s_j/(s_j+4).
This identity includes multiplicity and does not assume different
physical sectors are sampled. The normalized autocorrelation at lag k is
    sum_j w_j r(s_j)^(2k) / sum_j w_j.

On an N³ cube the finitely many softest modes carry O(N^(-5)) of the
unfiltered norm: their individual weights are O(N^(-2)), while the total
weight is order N³ (a positive fraction of frequencies has s_j bounded
away from zero). An exact unfiltered Gram statistic dominated by the
rest of the spectrum can therefore report negligible overlap even though
the observable does couple to the softest mode.

Instead apply a positive-time preparation: K^floor(tau/a) to the
centered state, tau>0, K the normalized transfer. Its squared norm has
weights w_j exp[-2 floor(tau/a) g(s_j)] with g=4 asinh(sqrt(s)/2).
Now let N=floor(R/a), R>0 fixed, in the Gaussian family. For tensor
multi-index k with at least two positive coordinates, there are
(number of positive coordinates minus one) spatial modes and
    a^(-2) s_k -> pi² |k|²/R²,
    g(s_k)/a -> 2 pi |k|/R.
Multiply the prepared vector by a^(-1). Its squared norm has limit
    (dim G/8) sum_k m_k (pi² |k|²/R²) exp[-4 pi tau |k|/R],
which is finite and strictly positive. Domination for fixed R follows
from c_R |k| ≤ sqrt(s_k)/a ≤ C_R |k| on k_i∈[0,N] by the sine bounds,
and from asinh(x)/x bounded below on the finite range of sqrt(s_k)/2.
The same argument passes every extra fixed physical autocorrelation lag.
The softest multiplet contributes a strictly positive fraction at fixed
R and tau. As R grows, no fixed low individual mode retains that
fraction uniformly. Nevertheless, for any positive threshold Gamma,
the Gaussian infinite-volume normalized spectral weight below Gamma is
positive: divide these sums by R³ and use Riemann integration over
3-dimensional positive octant with radial density proportional to
r^4 exp[-4 pi tau r] and E=2 pi r. Terms with fewer than three nonzero
coordinates are lower order in R. This is a genuine gapless **Gaussian**
control, not an interacting witness.

The practical change for the tuned Wilson test is to compare
**positive-time prepared plaquette-action states**, not equal-time
renormalizations of the total action and not increasingly long bare
transporters. Gauge invariance and finite-box matching already hold
for this local choice. The instrument must still enforce independently
matched local scalar renormalization, the appropriate physical smearing
and vacuum, and bona fide error control through refinement. In particular
the Gaussian factor a^(-1) is a calibration, not a renormalization prescription
for Wilson; constants that cancel in a ratio cannot fix a zero limiting
norm. One tested local scalar does not cover the complete physical
Hilbert space.

## 8. Mark placement check: spatial and temporal plaquette insertions can cancel

A compact Wilson insertion spanning one time step is available without
choosing a stress-tensor basis. For independent spatial and temporal
couplings beta_s,beta_t, put B_s=partial_(log beta_s) T and
B_t=partial_(log beta_t) T, with the same normalization as section 1.
Their kernels mark respectively minus half the spatial action on each
end (scaled by beta_s), and minus the temporal plaquette action sum
(scaled by beta_t and centered by the one-link normalization). The
physical vector is (I-P_vac)B_s phi/lambda0, likewise for B_t, so the
electric normalization derivative cannot affect the state. The
positive-time preparation of each vector gives the registered two-by-two
Gram on one common bath and one common geometry. Relative signs are
observable in its off-diagonal entries; separate absolute correlators
cannot detect destructive interference.

The Gaussian check can be calculated exactly. For one spatial mode, write
the kernel as exp[-alpha(z-z')²/2 - sigma(z²+z'²)/4] times a scalar.
Here alpha=beta_t/beta and sigma=s beta_s/beta, evaluated at
alpha=1, sigma=s, using charts fixed at the reference beta. Put
c=sqrt(alpha sigma+sigma²/4). The Gaussian ground state is
const exp(-c ||z||²/2). For a normalized ground vector phi and an
excited vector u, differentiating T phi=lambda0 phi gives
    <u,dot T phi>/lambda0 = (1 - lambda_u/lambda0) <u,dot phi>.
The dot-phi component is -(dot c/2)(||z||²-d/(2c))phi, with
d=dim G. Thus the full Gaussian spectral weight of this mode in a
marked transfer vector is d/8 (dot c/c)^2(1-r(s)^2)^2.

* Moving the two log couplings in the same direction gives dot c/c=1.
  The soft weights are order s.
* Moving them in opposite directions, increasing alpha while decreasing
  sigma, gives dot c/c=-s/(s+4). The soft weights are order s³.

So a wrong relative sign can hide the slow mode by **four extra powers of
the box width** at fixed tensor mode in this calibration (s~N^-2).
This is a mark-placement diagnostic, not identification of the renormalized
trace of the stress tensor. The first surviving term in the difference is
not generally zero. Any same-source proof must carry the relative sign
and lattice-to-continuum operator matching, not inherit a sign from
separate absolute estimates.

This marked Gaussian limit also follows for each fixed compact Wilson box:
differentiate the kernels at the reference beta with the rescaling held
fixed, not a previously taken limit. The spatial derivative inserts an
endpoint beta D factor; D≤C||log U||² in the identity neighborhood, so
Gaussian bounds with a polynomial factor apply. Outside the neighborhood
a polynomial beta factor still loses to the strictly positive action
cost. Each temporal derivative inserts either beta D in a conditional
link density or the scalar from its normalization. Uniform bounds and
local convergence follow from u exp(-u)≤C exp(-u/2), the uniform
bound of beta E_beta[D] (same tail estimate and Z_beta bound), and
dominated convergence for the scaled tree increments, including those
carrying the mark. Thus the differentiated kernels converge in
Hilbert-Schmidt norm by the same reasoning as section 2, then the compact
marked vectors converge using the convergence of phi and lambda0.
None of the domination constants is a fixed-physical-size estimate.

## 9. Tuned-source admission: compare residuals only in the tested window

The existing scalar-match control shows the bare plaquette action need not
equal a registered transported-curvature observable at finite mesh (the
single central-link flip distinguishes them). Do not recycle the bare
checker as a tuned result. A less demanding proxy comparison is available
if state vectors are actually matched in one vacuum Hilbert space, with
K=e^(-hH) at a physical lag h and L=K^(s/(2h))(1-K)^1/2. For an energy
threshold Gamma use q=e^(-h Gamma). With exact source u and proxy v the
paired norm is ||Lu||², and the signed band test is
    S(u)=<Lu,(K-q I) Lu>.
It is a three-lag correlation combination, annihilates the vacuum, and
S(u)>0 implies nonzero spectral weight strictly in (0,Gamma).
On one common law, a **filtered** individual residual
||L(u-v)||≤epsilon ||Lv|| implies
    |S(u)-S(v)| ≤ max(q,1-q)(2epsilon+epsilon²)||Lv||².
The same relative error gives ||Lu||≥(1-epsilon)||Lv||. A proxy can
therefore pass despite an uncontrolled unfiltered residual entirely in the
vacuum or sufficiently high energy. One cannot substitute an error bound
from a different boundary law, use the result with a vanishing limiting
norm, or use it to prove an all-state gap. The constant here is sharp for
a generic self-adjoint contraction with unrestricted directions at the
band endpoints. Its application requires the actual matched and proxy
sources, the three Gram lags and the filtered residual (a mixed-source
Gram) on the same tuned Wilson family; none was certified here.

The square CLI compact calibration reconstructs the eigenfunctions of
M E M from the left singular vectors of M E^(1/2), then checks both signed
marks in that physical representation. At beta=1024 the signed
opposite/same matrix-element ratio is -0.499830883, consistent with -1/2.
This uses an unverified floating-point character truncation and quadrature
(cutoff-doubling is not a rigorous interval enclosure); the mathematical
fixed-box limit is separate.
