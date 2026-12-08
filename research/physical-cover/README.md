# One physical cover: exact Wilson bounds, an interface counterexample, and the overlap repair

**Outcome:** Both inequalities hold on the nominated Wilson cover at every
fixed finite regulator, but the derived constants do not survive
refinement. The hard cover is unsuitable as a general continuum proof
instrument: the static inequality fails to be uniform even for a
known massive free field. A specific overlapping replacement passes
both gates in that free control. Its interacting Wilson constants are
unproved. None of these facts is a proof of gaplessness.

## Fix the geometry before testing

Spatial torus of side 2M, integer M≥1, mesh a=1/N, N≥2.
Tile by unit cubes and use the eight triples of tile parity as colors.
An oriented spatial link belongs to the tile of its basepoint.
Use the same cover for both exact inequalities, and use physical time
lag τ=1 (N temporal steps for isotropic spacing). The actual SU(2)
Wilson couplings are beta_t=beta_s=beta. Weak isotropy eventually
requires increasing beta along an identified physical trajectory.
Nothing below calibrates a bare sequence to the Clay target.

## Actual finite Wilson inequalities on that cover

Let E=3(2MN)^3 be the number of spatial links, P=3(2MN)^3 the number of
spatial plaquettes, and s=3(MN)^3 the number of links in one active color.
Use the stationary transfer law at each fixed finite cutoff.

- **Dynamic:** in temporal gauge factor a transfer step as
  K(x,z)=D(x)D(z) prod_e exp(beta_t q_x(e)·q_z(e)), with SU(2) links
  represented by unit quaternions. For x,x' with identical inactive
  links, the ratio of the two rows, apart from D(x)/D(x'), lies in
  [exp(-2 beta_t s),exp(2 beta_t s)]. Multiplying by any remaining
  positive transfer and integrating preserves these bounds. The stationary
  ground-state factors cancel in the cross-ratio; comparing all pairs
  of future walls gives cross-ratio ≤exp(4 beta_t s). Row normalization
  and averaging over the active inputs imply that each conditional row
  dominates exp(-4 beta_t s) times its own conditional future marginal.
  The independent part has zero centered predictor, and the remainder
  retains both centered marginals. Hence conditional squared maximal
  correlation is at most **(1-exp(-4 beta_t s))²**. The real
  full future-wall dependence is included; no assumed product of
  separate cube channels is used.
- **Static:** the same positive kernel has row ratio at most
  R=exp(2 beta_t E+beta_s P), this time for arbitrary spatial slices.
  Its strictly positive finite-cutoff Perron function therefore has
  sup/inf at most R. The stationary slice density φ² relative to
  product Haar has max/min at most R². In product Haar, conditional
  variance factorizes with K=1 on the partition. Comparing
  unconditional and conditional squared residuals as infima over
  predictors gives **K≤R²=exp(4 beta_t E+2 beta_s P)** for the actual
  Wilson slice law. The proof also bounds covers containing the hard
  partition by monotonicity of conditional variances.

These are analytic finite-regulator upper bounds, not measurements of
the optimal constants. In particular a diverging upper bound on K does
**not** establish that the optimal Wilson K diverges. A static estimate
on the bare spatial action would not substitute for this vacuum marginal.
The factors above are useless as the numbers of links grow. One needs
attenuation through the temporal slab and localization in physical blocks,
not sharper arithmetic on the same global oscillations.

## The hard cover cannot be assumed to work: a gapped countercontrol

Use a three-dimensional spatial massive Gaussian free relativistic
field with mass 1 and oscillator frequencies
omega(k)=sqrt(1+(-Delta_a)(k)). Its energy gap is exactly 1 at every
cutoff. The same hard parity cover has **no mesh-uniform static K**.

On a torus of side 2, take the unitary tangential average F of the field
on the plane x=0, and its adjacent plane replica G on x=-a.
For the four colors with odd x parity, F is already measurable outside
the active set. For the four even colors G is outside it. The static
right side is therefore at most 4 E|F-G|². With L=2N and
s_j=sin(pi j/(2N)), its exact free Fourier sums are

    Var(F) = (1/(2N)) Σ_j 1/(2 sqrt(1+4 N² s_j²)),
    E|F-G|² = (1/(2N)) Σ_j 2 s_j²/sqrt(1+4 N² s_j²).

For 1≤j≤N the frequency is at most 4j, while the second sum is ≤1/N.
Thus K≥H_N/64, with H_N the harmonic sum. This diverges logarithmically.
Physically the hard interface lets inactive variables on the neighboring
plane almost predict this particular fluctuation. The test falsely
demands a stronger property than the actual gap, even for a free field.
It is not an argument that weak-isotropic Wilson is gapless or that its
hard-cover K must diverge.

An actual **Wilson falsifier to test** puts a fundamental winding trace f
along x at y=z=0. Only two colors intersect it; a parallel trace f' at
y=-a avoids both. Thus the sum of the eight conditional variances is at
most 2 E_pi |f-f'|². On the spatial torus center symmetry gives E f=0.
For the normalized trace f, f²=(1+chi_spin1(W))/4.
Spatial site reflection in the two opposite planes splits the winding
loop into a path and the inverse of its reflection. In matrix entries
the spin-1 trace expectation is a sum of squares of conditional
expectations given the fixed planes: no plaquette spans both open
halves, and their conditional laws are reflected copies. Hence
Var(f)≥1/4 in finite periodic Wilson, and in its fixed-cutoff stationary
limit. A uniform K therefore requires

    K >= 1/[8 E_pi |f-f'|²].

Proving the denominator tends to zero would **refute this specific
Wilson hard-cover inequality**, not the physical gap. This alignment
is not proved. Elementary comparison across the narrow ribbon only
bounds its squared difference by twice the ribbon length times its
sum of plaquette deficits, which is not small from the available
single-plaquette bounds at logarithmically growing beta. Bare long
loops can also have ultraviolet perimeter effects. Do not replace
this conditional test by a claim about the actual continuum.

## Change the instrument explicitly: overlapping colors

Pad each unit cube by a fixed quarter-unit in all spatial directions.
Same-parity blocks are still separated; different colors overlap.
This is a **different cover**, not a claim that the original cover passed.
It removes the above adjacent-plane shortcut and has a certified
massive-free calibration:

1. For the free field of mass m>0 the slice precision is proportional
   to A=sqrt(m²-Delta_a). Multiply the even/odd one-dimensional piecewise
   linear partitions of unity to get eight weights χ_c supported on the
   padded colors. Their vector Lipschitz constant squared is at most 24:
   each one-axis pair switches over a half unit with slopes at most 2,
   and each other axis pair has Euclidean norm at most 1.
2. The heat-kernel representation of A separates m||v||² and a positive
   difference form on pairs of sites. Apply
   Σ_c |χ_c(x)v(x)-χ_c(y)v(y)|² ≤ 2|v(x)-v(y)|²
   +2|v(y)|²||χ(x)-χ(y)||². The walk heat kernel has expected squared
   physical jump distance ≤6t, also after periodization. Integration
   against e^(-m²t) t^(-3/2)/(2sqrt(pi)) bounds the added term by
   (72/m)||v||², and A≥mI. Therefore
   Σ_c ||χ_c v||_A² ≤ (2+72/m²)||v||_A².
   Duality applies this decomposition to the conditional covariance
   on each color, proving the static bound for linear observables.
   On Gaussian Wiener chaoses each conditioning projection is the
   tensor power of its first-chaos projection. Since
   I-P^(tensor n) >= (I-P) tensor I^(tensor n-1),
   the same sum bound holds for every square-integrable function.
3. The free future is Y=e^(-τA)X plus independent Gaussian noise with
   covariance Q=Σ(1-e^(-2τA)), Σ=(2A)^(-1).
   Conditional covariance of the initial active set, embedded into
   the full state space, is ≤Σ. Thus its normalized observation
   signal-to-noise matrix is bounded by
   Q^(-1/2) e^(-τA) Σ e^(-τA) Q^(-1/2), with norm at most
   e^(-2mτ)/(1-e^(-2mτ)). The Gaussian conditional squared maximal
   correlation is at most e^(-2mτ) (diagonalize the whitened Gaussian
   pairs and use Hermite polynomials). This holds for the **same**
   padded cover and all inactive values.

So both gates pass uniformly for the massive Gaussian with overlap.
The actual weak-isotropic SU(2) proof must replace Gaussian localization
and observation formulas by gauge-invariant conditional variance estimates
on *interacting* padded blocks. Proving the overlap repair for a free
control does not establish that it fixes Wilson.

```sh
python research/physical-cover/check.py
python infinite_cube.py block-screen --control
```
