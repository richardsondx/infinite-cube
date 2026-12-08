# Weak isotropic Wilson: a transferable rough-block bound, not a gap

For an interior four-dimensional SU(2) Wilson box, a large *average*
plaquette deficit can be ruled out in transfer-operator norm even in weak
isotropic coupling. This removes one particular class of bad histories,
not the soft, coherent gauge-field configurations that might control the
mass gap. The estimate works at finite spatial volume uniformly over all
spatial periods that contain the designated block; it is not a global
ban on rough blocks throughout infinite space.

## What is checked

Write the action weight as exp(-b sum v_p), with
v_p = 1 - Re tr(U_p)/2. Let the block have L intervals per axis,
M = 6 L²(L+1)² internal plaquettes, C = 24 L(L+1)² crossing plaquettes,
and r = 4 L(L+1)³ - (L+1)⁴ + 1 unconstrained links after tree gauge.
For b >= 1 and positive threshold u, every exterior configuration has

    Pr(mean internal deficit >= u | exterior) <= min(1, exp(-D)),
    D = b u M/2 - M - 8r - 2 b C.

This is a variant retaining the exact tree rank and crossing count in
[the Wilson-box estimate of Theorem 35](https://www.preprints.org/frontend/manuscript/45164ff2d060ed374e9d7894f6574814/download_pub).
In particular if L >= b and u = 36/b then D >= M.

For completeness: the crossing interactions cost at most exp(2 b C)
in the conditional exponential moment of (b/2) times the internal
deficit sum. The remaining factor is the free-box partition ratio
Z(b/2)/Z(b). Use a spanning tree in the base transverse slice and all
axial links. At each new slice the axial plaquettes give independent
Haar coordinates for each transverse link there, conditional on the
previous slice. Induct in the base slice. This supplies r independent
plaquette coordinates; dropping all other positive action terms gives
the upper bound Z(b/2) <= (C_H b^(-3/2))^r. For the lower bound on Z(b),
keep each of the r independent tree-gauge *links* within angular radius
(8b)^(-1/2) of identity; then b v_p <= 1 on every plaquette. The radius
ball mass is at least c_H (8b)^(-3/2). Take C_H = pi^(5/2)/2 and
c_H = 25/(54 pi) by integrating the SU(2) angle density
(2/pi) sin²(theta). These yield log(C_H 8^(3/2)/c_H) < 8.
Exponential Markov gives D.

## Transfer interpretation

Leave one layer between the block and each temporal endpoint of an
n-step slab (n >= L+2). Condition first on every link outside the block,
then on just the endpoints. With Wilson weight the conditional law on
the block is exactly the one above, including when the slab action
splits the endpoint spatial weights in half: endpoint weights are fixed
by the conditioning. Equivalently one can use the gauge-projected Wilson
kernel integrating the temporal links. Gauge invariance preserves the
block event.

Let K_B be the normalized n-step transfer kernel integrating only paths
where the designated block is bad. Its entries are nonnegative and
bounded pointwise by p times the unrestricted normalized kernel T^n,
with p = min(1, exp(-D)). The same domination holds after the vacuum
ground-state transform. For arbitrary f and g,
|<g,K_B f>| <= p <|g|,T^n |f|> <= p ||g|| ||f||.
Hence ||K_B|| <= p, without asserting that K_B is positive semidefinite.
Disjoint interior blocks similarly give a factor p for each required
bad block by conditioning on the complement of one block at a time,
without an independence assumption. This does not control events on one
middle time slice or the union over the entire spatial volume.

Center the block in time so the time-reversed good-path kernel K_G is
self-adjoint. If Q is the projection off the vacuum and one could prove
Q K_G Q <= q Q for some q + p < 1 uniformly at fixed physical time,
then Q T^n Q <= (q + p) Q. This gives a physical regulator energy bound
of -log(q + p)/(na) on the gauge-invariant excited spectrum. The good-path
inequality is **not** proved. Nor is the continuum construction.

## Contractible-loop control

A local deficit screen cannot be substituted for coarse gauge-state
control. In a 4r-periodic spatial box, use identity links except
direction 2 at position x_1=j, where the link is
diag(exp(i alpha_j), exp(-i alpha_j)) with
alpha_j = (pi/(2r)) sin(2 pi j/(4r)). Keep the field constant in time.
The r-by-r square in directions 1 and 2, starting at j=0, is
contractible and has normalized trace exactly 0. In the identity
configuration it is 1. Every plaquette deficit in the shear is at most
pi^4/(32 r^4) < 25/(8 r^4), since nontrivial plaquette angles are the
nearest-neighbor differences of alpha. Thus the same physical loop
radius at finer mesh can retain an order-one effect with vanishing
deficits everywhere. This is an explicit field configuration, not a
probability estimate, state of small energy, or spectral counterexample.

## Reproduce

```sh
python infinite_cube.py isotropic-block-bound --beta 64 --cells 64 --spacing 1/64 --windows 3 --shear-loop-side 64
python -m unittest test_isotropic_block_bound -v
```

The checker outputs only the exponent, exact scale inputs and the
deterministic control. It does not measure conditional dynamics. The
next computational target is a conditional **coarse-loop** Gram study
for good paths, with actual fixed physical geometry and independent
evaluation. A proof would require bounds on all relevant directions,
not a sampled maximum, and separate constructive control of continuum
observables (including collisions).
