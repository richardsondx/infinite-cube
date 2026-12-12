# Block screening: a sufficient gap proof with two independently testable inputs

**Status:** an exact certificate structure, rational controls that defeat two
shortcuts, and a temporally uniform calculation on one interacting Wilson
square. No claim about the full weak-isotropic continuum.

## What instrument was missing?

A way to promote a **local** Wilson estimate to a statement about
**every** physical direction, without assuming vacuum mixing. A momentum
scan can reveal candidates; a finite positive spectral fit cannot do
this promotion. The two measurable quantities below have separate jobs.

Let X,Y be the actual joint Wilson slice variables at physical time
separation τ, with the same marginal π. Choose a fixed number m of
colors, each of which updates a union S_c of blocks (different colors may overlap); W_c denotes the
slice variables outside S_c. Use the physical (gauge-invariant) sector,
or prove the bounds on the larger space of all slice functions. For all
such functions f put B_c=E Var(f(X)|W_c).

1. **Static gate:** there is one constant K such that
   Var(f(X)) <= K sum_c B_c. This prohibits locking many blocks into one
   collective fluctuation that no color sees. π is the actual time-slice
   marginal, not the bare spatial Wilson action.
2. **Dynamic gate:** for each c, conditional on W_c, the full future wall
   predicts at most a fraction r<1 of the variance on the active color:
   Var(E[f(X)|Y,W_c] | W_c) <= r Var(f(X)|W_c). This is a conditional
   squared maximal correlation bound, not the covariance of a chosen
   loop or a mixing score for simulation draws. It can also be proved
   directly on the allowed subspace. Evidence from observing only a few
   future variables or trying fewer source functions bounds maximal
   correlation from **below**, not above.

Then D=E Var(f(X)|Y) is at least each
E Var(f(X)|Y,W_c), by the law of total variance. The dynamic inequality
bounds the latter below by (1-r) B_c. Summing at most m terms gives

    D >= δ Var(f(X)),       δ = (1-r)/(m K).

Consequently the norm of conditional prediction on the centered
sector is at most sqrt(1-δ). In the stationary physical vacuum,
this gives Δ >= -log(1-δ)/(2 τ) for the corresponding transfer T_τ.
The number of colors, K and 1/(1-r) must stay bounded through the actual
refinements and volume exhaustion. One factor deteriorating is not a proof.
One color covering everything is the original global inequality, not
a useful local reduction.

This requires showing screening of a **whole color**, not trivially
summing its single-block conditional variances. When its conditional
joint channel really is a product, the squared maximal correlation
tensorizes as the maximum for individual pairs: the tensor decomposition
has constant factors and at least one centered contractive factor in
each nonconstant sector. This is the [maximal-correlation
tensorization of Witsenhausen](https://doi.org/10.1137/0128010).
It is not enough that the boxes look visually separated. For an
interacting Wilson marginal one must actually control the departure
from product without paying an error exponential in their number.

## How this avoids a circular vacuum assumption

The prediction inequality makes sense on a finite periodic ring
even before identifying its vacuum. Cauchy–Schwarz gives
|E f(X)* f(Y)| <= sqrt(1-δ) Var(f(X)) for its centered observables.
If the **same** lower margin is proved for arbitrarily long periods at
each fixed finite regulator, the covariance inequality passes to the
selected vacuum as the period tends to infinity there, without using a
mesh-uniform mass gap to control this first limit. One must establish the
finite-regulator ground projection and compatibility with the selected
continuum witness separately. Finite-period diagnostics, or a proof
with a margin that vanishes as the period grows, do not suffice.

A second, exact conditional checker handles externally proved relative
errors: if two exact joint laws obey a J_ref <= J_actual <= b J_ref,
the reference dynamic defect retains at least a/b of its relative
margin (condition and write variance as the minimum mean-square residual).
The static K degrades at most by b/a for the same reason. Thus δ retains
at least (a/b)^2 of its value. The tool never infers a,b from samples or
assumes that finite quadrature captures continuous omitted functions.

## Analytic controls

- **Independent spins:** finite tables give a positive certificate and
  the one-color product test recovers the exact squared transfer norm.
- **Good dynamic gate, bad static gate:** take two almost always aligned
  spins with disagreement probability ε, and use a random single-spin
  heat bath. Condition on the other spin. Half the time the chosen spin
  is overwritten independently of its old value; revealing the update
  choice only gives the observer more information, so the squared
  correlation is at most 1/2 uniformly. Yet the symmetric spin direction
  has transfer eigenvalue 1-ε, and static factorization requires
  K>=1/(2ε). This is checked with rational matrices.
- **Good static gate, bad dynamic gate:** use a product slice law and a
  reversible kernel which randomly refreshes everything with probability
  ε and otherwise does nothing. K=1 but a collective transfer eigenvalue
  still tends to one.
- **A false disproof limit:** let ε tend to zero in the aligned-spin
  model, and tensor with an independent gapped spin. The soft aligned
  direction approaches energy zero and retains nonzero norm in the
  mixed state, but becomes a static phase label. In either selected
  aligned phase its centered norm is zero. The independent excitation
  remains gapped. A regulator near-zero value needs actual overlap in
  positive energy in one identified continuum phase, not merely visible
  variance in the mixed state. The spectral ledger's vacuum filter and
  its positive-band witness are separate validation gates.

## Actual Wilson controls

With zero spatial coupling, the temporal-gauge link transitions are
independent central convolutions with Haar stationary vacuum. The
all-spin single-link norm is the largest nontrivial character multiplier
I_2(beta_t)/I_1(beta_t); all higher spins are smaller. Thus exact product
screening at fixed physical time is independent of the number of links,
and restricts to gauge-invariant functions. The checker gives rational
Bessel enclosures for four meshes.

There is also a nonzero-interaction calibration: an isolated **single
spatial SU(2) Wilson square**, beta_t=N, a_t=1/N, beta_s=κ/N for κ=1/8.
It is a projected one-square transfer, not a cubic Wilson box. Write
c_d=I_d(N)/I_1(N) in dimension d. Conditional on temporal gauge, the
product holonomy of the four links evolves by a fourfold convolution,
restricted to conjugation-invariant observables. To bound its heat
kernel at time one for *all* temporal refinements, the one-link estimate
is

    I_(n+1)(N)/I_n(N) <= exp(-asinh((n+1/2)/N)).

Indeed the tilted angle variable t has mean this ratio, and integration
by parts gives N E(1-t²)=(2n+1)E(t); use E(t²)>=E(t)². For N>=1,
N asinh((n+1/2)/N)>=asinh(3/2)>log 3 for n>=1.
The electric convolution kernel at N steps therefore differs from 1
by at most Σ_(d>=2) d² / 81^(d-1) = 13001/256000 in sup norm.

At nonzero spatial coupling the N-step kernel lies between
exp(-κ) and exp(κ) times the electric kernel, because the normalized
plaquette trace is bounded by one. Thus it has a positive pointwise
lower bound l and an upper bound u. Normalize by its positive Perron
function φ to get the physical Markov transition. The eigenequation
shows each of its rows dominates (l/u) times the same probability law
proportional to φ times Haar. Revealing the common-refresh branch then
bounds the squared maximal correlation by 1-l/u. Using
exp(-2κ)>=1-2κ gives a rational **upper bound 115669/358668**
uniform in temporal refinement. This also tensorizes on disconnected
copies. It does **not** by itself control touching squares or keep β_s comparable
to β_t as the spatial grid refines.

As a second calibration, consider **two squares sharing an edge**, an open
seven-link spatial graph with both spatial plaquette terms present. Use
the product electric kernel on the seven links instead of reducing to
one holonomy. With time lag eight the single-link deviation is bounded
by the same series at x=3^-8. The electric product ratio is at least
((1-eps)/(1+eps))^7. Take β_s=1/(128N). Reinstating the two bounded
plaquette terms cost exp(-2·8·2/128) >= 3/4 in the minorization ratio.
The resulting squared norm is at most 640941/2500000 for the fixed
physical lag, uniformly in N, on the entire reversible Markov space
and hence also on its gauge-invariant restriction. This is a genuine
connected-interaction check, not merely a product of isolated magnetic
squares. The crude product and action losses are exponential in the
size and coupling of a block. They do **not** supply the m,K,r constants
on growing physical blocks at weak isotropic coupling.

## Exact ways to move toward either verdict

1. **First proof milestone:** at the actual weak-isotropic tuning, find
   one finite-color cover at a fixed physical block size. Obtain a
   uniform bound on the future-wall conditional predictor on one color,
   with a certified tail for omitted functions, and a separate static
   variance factorization estimate for the vacuum/time-slice law. A
   projected local-channel scan that finds a violating direction is
   useful to reject a candidate constant; a passing finite scan cannot
   certify the constant over unobserved directions and boundary choices.
2. **From proof gate to Clay:** establish an ordered Wilson limit and
   same-witness identification/nontriviality, and pass a common positive
   margin to a dense family in that theory. This must be done for each
   compact simple gauge group, not just SU(2).
3. **Disproof gate:** find actual normalized physical states giving
   strict positive spectral weight in (0,γ) for every γ>0 in one
   identified continuum theory. Reject sequences that hit a second
   vacuum or become null. Refuting an ingredient of this sufficient
   proof, or proving one candidate realization gapless, does not by
   itself negate Clay's existential claim.

Run `python infinite_cube.py block-screen --control`. Exact finite input
tables use kind `exact-stationary-joint-law`, ordered integer-coordinate
`states`, reversible positive rational `joint`, a coordinate
cover `colors` (overlap is allowed), `rho_squared`, and `factorization_K`. Optional
`external_relative_ratio` gives the conditional error calculation.
This is a deliberately small rational verifier; it does not derive
infinite-dimensional Wilson bounds and rejects ordinary floating samples.

[Official Clay problem statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).

### Padded separators: test retention and screening together

Run `python infinite_cube.py block-screen --separator-control` or pass an exact
JSON manifest of kind `exact-separator-joint-law`. Each atom is
`[X, I, W, Y, probability]`: the initial source state, its inactive exterior,
the additional separator history, and the full observed future wall. The four
labels are integer IDs; probabilities and floors are exact rational strings.
A manifest can include `probes` with one value per sorted source ID. Example:

```json
{
  "kind": "exact-separator-joint-law",
  "atoms": [[0,0,0,0,"1/2"], [1,0,0,0,"1/2"]],
  "retention_floor": "1/2",
  "screening_floor": "1/2",
  "probes": [[0,1]]
}
```

For every function of the specified finite source, write
$A=\mathbb E\mathrm{Var}(f\mid I)$, $B=\mathbb E\mathrm{Var}(f\mid I,W)$,
$C=\mathbb E\mathrm{Var}(f\mid I,W,Y)$, and $D=\mathbb E\mathrm{Var}(f\mid I,Y)$.
The two exact matrix checks are $B\ge\eta A$ and $C\ge\sigma B$. Since
$D\ge C$ by nested conditioning, both checks imply $D\ge\eta\sigma A$.
The direct check on $D$ is also reported: this sufficient route can fail even
when (D) passes. A zero denominator is reported as null, not perfect screening.
Failed matrix inequalities report a rational witness in the stated source order.

Controls include a separator retaining only 1% of the initial variance while
the future forgets 100% of that remainder, and an exact two-bit control in which
both single-bit probes retain all their variance but the separator reveals parity.
This is exact for the supplied finite law only. A histogram of independently
sampled Wilson walls does not provide an exact law, and coarsening a
continuous future wall changes the conditioning. The checker does not establish
separator product structure, extend from a finite source to the full Wilson
Hilbert space, or remove any cutoff.


### Alternative: bound only separator memory that reaches the future

Uniform retention is sufficient but not necessary. Work at fixed initial
exterior, with initial block state $X$, separator history $W$, and full
future output $Y$. Write $r$ for a uniform bound on the **unsquared**
conditional maximal correlation of $X$ and $Y$ given $W$. Let $b$ be the
maximal correlation of the following new joint law: draw $W$ from its
original marginal, then independently draw $X$ and $Y$ from their
respective conditional laws given $W$. This measures only the dependence
carried from $X$ to $Y$ through the separator.

For centered unit-variance probes $f(X)$ and $g(Y)$ set
$a=\|\mathbb E[f\mid W]\|_2$ and $c=\|\mathbb E[g\mid W]\|_2$.
The law of total covariance and Cauchy–Schwarz bound the absolute original
covariance by
$ r\sqrt{(1-a^2)(1-c^2)}+\min(ac,b) $.
Since the square root is at most $1-ac$, maximizing over $ac\in[0,1]$
gives $\rho(X,Y)\le r+(1-r)b$. Thus uniform bounds $r<1$ and $b<1$
suffice, without requiring a positive full-retention bound. The same bound
applies after conditioning on the initial exterior if the constants are
uniform almost surely there.

For a control take independent bits $U,V$, set $X=(U,V)$ and $W=U$, and
let $Y$ be a noisy copy of $V$ with positive probability of both outputs.
Full retention is zero on $f=U$, but $b=0$, and all the actual memory
is the noisy $V$ channel. Conversely, the estimate cannot omit $b$:
if $X=Y=W$, the conditional covariance vanishes, yet the true maximal
correlation is one.

For Wilson paths, testing $b$ would require the **single-copy** separator
marginal followed by two independent conditional interiors, not the
separator distribution from two unnormalized slabs glued together. In density
notation the correct resampled endpoint density integrates
$p(x,w)p(y,w)/p(w)$ over $w$, omitting zero-mass support. This is a
conditional reduction, not a bound on $r$ or $b$ in weak-isotropic Wilson.

## Search the full finite transfer

```sh
python infinite_cube.py block-screen examples/collective-slow.json
```

Add an optional `positive_energy_q` between zero and one to an exact
stationary joint law. With $P=\mathrm{diag}(\pi)$, joint table $J$ and
$T=P^{-1}J$, the checker tests
$(I-T)^T(qP-J)(I-T)\succeq0$ independently of the color bounds.
Reversibility makes the range of $I-T$ the orthogonal complement of
**all** stationary directions in the physical weighted norm.
A negative direction gives a state in this range. One further transfer
step suppresses faster components. Positivity of the spectrum ensures
the Rayleigh quotient cannot decrease. The report includes the squared
norm, quotient and normalized defect for direct verification.

In the supplied two-bit table each bit alone has zero time correlation.
Parity has transfer quotient $49/50$ and normalized defect $1/50$.
The example is synthetic. A coarse observation can hide other modes.
A pass on a projected table alone cannot bound the full Wilson transfer.
For a refinement study, compare the same physical lag, preserve the
stationary law and justify the lift of each observable to the original
space. Track the norm and all mixed overlaps under refinement before
drawing conclusions about a continuum state.
