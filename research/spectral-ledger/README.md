# From Infinite Cube to a spectral ledger

**Status:** A conditional proof/disproof representation and executable controls.
No construction of the selected continuum theory and no continuum Wilson
mass-gap estimate are claimed.

The Cube draws where a state is supported. It does not tell whether **any**
normalized state, including a linear combination or a state supported far
beyond the tested sizes, can have energy arbitrarily close to zero.
Finite Wilson sampling remains useful to find candidate words, refute
proposed finite inequalities and calibrate estimators. It is not the
source of a continuum proof.

## A representation that covers all states if its inputs are proved

In one nontrivial selected continuum reconstruction let T=e^(-tau H) at fixed
physical time tau>0. Take a sequence of normalized fixed word states v_j whose
linear span is dense. The weights 2^-j define a faithful positive trace-class
test operator A=sum_j 2^-j |v_j><v_j|. Use the positive measure

    mu(B)=Tr[A 1_B(T) (I-T)^2],
    m_k=integral lambda^k dmu(lambda).

The filter kills the entire vacuum/zero-energy sector. No positive-energy
spectral projection can be invisible: if the trace is zero, each term is
zero, and boundedness plus density forces the corresponding projection
to be zero off the vacuum. For nontrivial excitation spectrum, let s be
the upper edge of this measure. Then

    lim m_k^(1/k) = s,
    gap edge = -log(s)/tau,
    radius of sum m_k z^k = 1/s.

The root limit uses the lower bound from the positive mass above any
r<s and the upper bound m_k <= mu([0,1]) s^k. Even if the sum at depth k
only includes the first J(k) states with J(k) tending to infinity arbitrarily
slowly, the edge identity remains unchanged: lower-bound the root by any
one permanently included state and then take their supremum. This is an
expanding diagonal, **not** an exchange of the continuum and large-time limits.

**A proof target on a single sequence:** prove, for the identified continuum
theory, m_k <= C q^k for all sufficiently large k, with one q<1.
It also suffices on the expanding diagonal. Alternatively prove that the
positive partial sums at one z>1 stay bounded at every depth. A numerically
continued signed resolvent value at z>1 does not suffice. Establish the
nonzero physical state space separately: vanishing moments do not establish
nontriviality or existence.

**A disproof target for that same theory:** demonstrate spectral support
arbitrarily close to 1 from below. For a single fixed q<1 strict positivity
of m_(k+1)-q m_k rules out absence of spectrum above q in this vacuum-filtered
measure. Apply at thresholds tending to 1 for gaplessness. This still does
not negate Clay's existential claim if another admissible construction for
that group might be gapped.

## Why longer fitting cannot certify the positive result

The command below constructs two positive spectral measures with *exactly*
the same moments through the chosen depth. One is supported at finite nodes
<=1/2. The other adds a positive geometrically weighted tail with support
tending to 1. Lagrange interpolation shifts the bounded-node weights so
all displayed moments agree, without making any negative. The tail
weights have finite inverse vacuum-filter mass, so both examples can be
realized as filtered trace measures of positive diagonal transfers.
Rescaling both by a common small factor permits normalized faithful
trace probes plus a vacuum weight. These examples are not Wilson theories;
they refute inference from a finite list of moments, even if exact.

Even smooth boundary behavior is insufficient: a gapless model with
lambda_j=1-1/j and weights proportional to 2^(-j²) has finite derivatives
of every order as the generating series approaches z=1 from below. Yet
its convergence radius is 1. This is why the target is an analytic bound,
not visual smoothness or numerical extrapolation.

## Grade the next scale-to-scale proof attempt

Choose one z0>1 and define the positive partial sum F_R,a,M(z0) on the
matched physical ledger at mesh a and volume R, to depth M. A useful
scale-flow lemma would bound the *increase* under each refinement by a
summable budget independent of M. Taking each fixed M through the
prescribed mesh limit, then the volume limit, gives a common bound in M
if the anchor and both telescoping budgets are uniform in M. Monotone
convergence in M then gives the edge bound. A recurrence that works only
up to observed M, or a continuum limit at fixed M with no common budget
in M, does not grade. This is a sufficient proof route, not a proved
Wilson estimate. Look first for a coarse transfer comparison at a
constant physical blocking size that provides such a budget without
replacing the isotropic action by its solvable anisotropic calibration.

## A narrower companion: a positive window on the same quotient

After positive-time filtering, D(F)=<F,e^(-2sigma H)F>. Let
B(F)=epsilon int_0^L exp(-epsilon t)[D(F)-<F,e^(-(2sigma+t)H)F>] dt.
It integrates the positive relative loss against a fixed physical-time
window. Its spectral multiplier on the filtered norm is increasing,
zero only at zero, so B>=cD for all centered dense words with c>0 is also
equivalent to a gap. Lattice-time left/right quadrature brackets the
window with deterministic gap <= (1-exp(-epsilon a))D, by Loewner
monotonicity and telescoping the decreasing quadrature weights. This is
only time discretization error, not statistical, thermal, or matching error.

The smallest useful Wilson experiment is a 2x2 full form on two independent
fixed-physical centered words, across two meshes, two support widths and
two positive filter times. Use the smallest relative quotient, verify its
reference norm, and keep the selected-vacuum and cutoff errors explicit.
A passing finite subspace retains the route, not dense coverage. The
analytic task it grades is a mechanism for the least-tested slow sectors,
not a higher-precision fit on a known direction.

## Run the checker

```sh
python infinite_cube.py spectral-ledger twins --depth 12
python infinite_cube.py spectral-ledger plaquette --beta-temporal 2
python -m unittest test_spectral_ledger -v
```

In the actual **zero spatial coupling** SU(2) temporal Wilson control the
Haar-vacuum transfer convolves each link with the Wilson kernel. The
fundamental-character eigenvalue is I_2(beta)/I_1(beta), from the SU(2)
Haar angle integral with normalized trace; a square plaquette uses
four distinct links, so its eigenvalue is the fourth power. The command
encloses it with positive Bessel series and rational geometric remainder.
This is one solvable lattice channel, not an interacting isotropic
continuum result. The existing volume-uniform small-anisotropy result
provides a second, genuinely interacting calibration of what a uniform
bound looks like; it is still at fixed spatial spacing.

`spectral-ledger grade MANIFEST --q 3/4` checks a strictly positive
moment-contrast witness when rigorous intervals have been supplied
independently. The schema has `kind: "externally-bounded-filtered-moments"`,
a nonempty `basis_description`, and `intervals: [[lower, upper], ...]`
in consecutive moment order starting at k=0. Exact fractions can be strings.
The arithmetic does not verify the continuum theory or the provenance
of external error bounds. Ordinary finite-periodic Monte Carlo reports are
rejected, not promoted. For example, finite-time thermal transitions can
make small excitation *differences* even when the vacuum spectrum is gapped.

The two prerequisites for a Clay verdict remain distinct: construct and
identify a nontrivial admissible continuum theory for each compact simple
gauge group, then prove the positive spectral edge bound on that same
construction. See the [official problem statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

See the [time-doubling test](doubling.md) for a conditional tail bound and its Lean check.
