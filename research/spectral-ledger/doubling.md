# Checking a time-doubling bound

Use one fixed nonzero, vacuum-filtered positive spectral measure. Normalize
its correlations by its total mass. For base physical time $t_0>0$ write
$C_j=m_{2^j}/m_0$ where $m_k$ is the correlation at $k t_0$.
An expanding probe bank changes the measure and cannot be substituted in
this calculation without an additional comparison.

```sh
python infinite_cube.py spectral-ledger doubling examples/doubling.json --A 2 --B 1
```

The input uses the same consecutive filtered intervals as `grade`.
Supply rational $A,B\ge1$. The proposed inequality is

$$C_{j+1}\le A B^j C_j^2.$$

Each row bounds $m_0 m_{2k}-A B^j m_k^2$ at $k=2^j$.
A strictly positive lower endpoint refutes that envelope for the supplied
law. An interval straddling zero is unresolved. Neither outcome refutes
a mass gap. The [consistency test](../long-time-trace/README.md#moment-consistency-and-automatic-search)
runs before the comparisons.

## Why the last anchor matters

Put $D_j=A B^{j+1} C_j$. The proposed inequality implies
$D_{j+1}\le D_j^2$. Thus if the last measured anchor is $J$ and
$D_J\le u<1$, **assuming the bound for every future step** gives

$$ C_{J+n}\le u^{2^n}. $$

Any positive normalized weight $w$ where $e^{-2^J t_0 E}\ge x>u$
would give $C_{J+n}\ge w x^{2^n}$, a contradiction for large $n$.
Taking a countable sequence $x\downarrow u$ excludes the entire open
band. The conditional energy floor is $-\log(u)/(2^J t_0)$.
Earlier steps need not satisfy the bound to use a separately proved
tail starting at $J$. The CLI flags a failed global proposal even then.

The example has two equal weights at transfer values $1/4,1/2$.
For this synthetic law $(a^2+b^2)/2\le 2((a+b)/2)^2$ proves the
envelope at every step. The final anchor at four base lags gives
$u=17/256$. The exact floor is $\log(2)/t_0$, above the conditional
lower bound. The program only checks the supplied prefix.

For a gapless control use density $3(1-x)^2$ on $[0,1]$.
Its moments are $6/((k+1)(k+2)(k+3))$. The ratios grow at most
polynomially in $k$ but the strict anchor condition fails for $A=6,B=8$.
A useful inequality must control both the growth and the constants.

## Formal check and physical requirements

[Doubling.lean](Doubling.lean) proves the scaled induction and the
contradiction with positive band weight. To start at $J$, replace
$A$ by $A B^J$ and shift the sequence. Run in a Lean 4.32.0 project
with Mathlib revision `81a5d257c8e410db227a6665ed08f64fea08e997` using
`lake env lean /absolute/path/to/Doubling.lean`. The theorem assumes
the recurrence. It does not formalize the measure construction or its
identification with physical states.

For a selected packet the conclusion covers only its spectral measure.
For a full gap, establish nontriviality and totality of the
[fixed ledger](README.md) in one admissible theory. A practical target is
to prove the cross-multiplied inequality first at each fixed physical
lag, with regulator errors vanishing in the prescribed mesh and volume
limits and common $A,B$ for all indices. This avoids interchanging the
large-time and continuum limits. No such weak-isotropic Wilson estimate
is supplied. The spectral argument is independent of the gauge group.
The physical inputs must be proved for each group separately.

## Wilson calibration at zero spatial coupling

Run `python -m unittest test_moment_feasibility.MomentTests.test_wilson_electric_channel`.
For the single plaquette channel at temporal coupling 2, the existing
`plaquette` control encloses $x=(I_2(2)/I_1(2))^4$ in $[l,h]$.
This is one transfer eigenmode, so its normalized filtered moments are
$x^k$ and the doubling ratio equals one identically. Bounding moments
separately by $[l^k,h^k]$ loses that equality. The checker returns
`prefix_unresolved` at $A=B=1$. With $A=2,B=1$ it verifies both
observed steps and $2h^4<1/300000$ at four steps. The analytic
single-mode identity supplies the tail in this calibration only.
The test says nothing about other channels or isotropic refinement.
