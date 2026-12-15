# Exporting selected Schwinger data

The real-time adapter starts **after** reconstruction. A raw hierarchy still needs a validated
continuation, a boundary-limit error estimate and the conversion to a selected
word with controlled smearing and cutoffs. No such data are bundled. The
exporter computes conditional enclosures once whole-cell bounds on the
reconstructed real diagonal correlation are available.

## Reproduce

Use Python 3 with the standard library.
```sh
python3 -B infinite_cube.py schwinger-export schwinger_cells.json > moments.json
python3 -B -m unittest -v test_schwinger_export
```

The synthetic test uses a unit vector with energy density exp(−E) on E ≥ 0.
The real correlation 1/(1+t²) decreases across 23 cells ending at R = 23.
The supplied tail is [0,1/530]. Each moment encloses 1/(1+n) through n = 5.
For example the first positive lag lands within [0.4763,0.5237].
This control is gapless.

## Input contract

Copy the fixture structure. Supply integers or rational strings for numbers,
a positive physical step tau, a cutoff strictly between zero and one, and an
integer last_lag ≥ 3. Supply consecutive words starting at 1 with the same
six context strings. For external data use kind `externally-enclosed`.
Each word records its identity, external evidence, squared norm interval,
consecutive rows [a,b,lo,hi] enclosing Re D(t) **for every t in [a,b]**
from 0 to R, and optionally a tail interval valid throughout [R,∞).
Omitting it uses ± the squared norm upper bound. Sample points alone
are insufficient. For example a certified bound M on the first energy
moment permits broadening a midpoint interval by M(b−a)/2 on either side,
by the Lipschitz bound for cosine. M must be established independently.

The SHA-256 digest covers the parsed JSON reserialized with sorted keys,
ASCII escaping and compact separators. Save this output with the original
source and the adapter result. Labels and hashes do not authenticate the
character, evidence, spectral assumptions, or completeness of the words.

## Arithmetic guarantee

For a vector v in one selected representation with H ≥ 0, write
D(t) = ⟨v,exp(itH)v⟩ and C(n) = ⟨v,exp(−n tau H)v⟩. C(0) is the squared
norm. For s = n tau > 0, the Fourier transform of s/(π(s²+t²)) is
exp(−s|E|). Integrating against the finite positive spectral measure and
using evenness of Re D gives the integral of Re D(t) against
2s/(π(s²+t²)) on t ≥ 0. A cell weighs F(b/s)−F(a/s), with
F(x) = 2 atan(x)/π. The tail weighs 1−F(R/s).

The code encloses F using reciprocal and π/4 reflection identities,
π/4 = atan(1/2)+atan(1/3), and 28 and 29 alternating terms at arguments
≤ 1/2. It rounds outward on a 2⁻⁵⁶ grid. Full interval products preserve
negative signs. Intersections use unitarity and 0 ≤ C(n+1) ≤ C(n).
No finite grid proves convergence or the all-degree Bernstein estimate.
At long lags a fixed R loses most kernel mass into the tail. Resolving
high-degree differences also needs tighter input and arithmetic precision.

Use `--bins` to produce Bernstein rows at degree last_lag − 1. Row i
uses the factor 2⁻ⁱ/(1+Cᵢ(0)). Entry j takes binom(n,j) times
the alternating difference of order n−j+1 starting at Cᵢ(j), with
positive leading term. Interval dependence can make these bins very wide.

## Direct scalar Schwinger queries

For a separate Osterwalder–Schrader (OS) input set observable to
`reflected-scalar-word`. Keep context, kind, cut, last_lag and the word
metadata. Replace cells, norm_squared and tail with an insertions list,
for example `[["A","A*","1/2",[0,0,0]]]`. Each insertion gives a label,
its reflected adjoint label, strictly increasing positive time and position.
Use `--plan` to generate queries. Copy each queries array to the input word,
add values in the same order as [lo,hi] pairs for the full reflected
Schwinger expectations and record their evidence. Run without `--plan`.
Left times are reversed and negated, right times advance by n tau.
This assumes the scalar OS inner product and semigroup reconstruction with
the provided labels. It cannot verify those assumptions or identify this
representation with another selected theory. Use distinct contexts.
