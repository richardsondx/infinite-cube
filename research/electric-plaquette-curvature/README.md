# A single Wilson square predicts the wrong collective gap shift

**Scope:** SU(2), fixed spatial lattice, perturbation at the electric anchor.
This is a mathematical obstruction to an isolated-square argument, not
a gap-closing result or a bound on the weak-isotropic continuum. For the
transfer-to-Hamiltonian framework, see the
[canonical lattice formulation](https://doi.org/10.1103/PhysRevD.11.395)
and [temporal transfer limit](https://doi.org/10.1103/PhysRevD.15.1128).

For the anisotropic Hamiltonian on a periodic cubic spatial lattice of side
L>=5, put H0=2 sum_e j_e(j_e+1) and
H(kappa)=H0-(kappa/2) sum_p chi_p, with chi_p the unnormalized fundamental
plaquette character. The constant state is the electric vacuum. The first
gauge-neutral shell at energy 6 is spanned by the normalized Haar characters
of the elementary plaquettes: a nonempty neutral fundamental edge set
must close, four links are the shortest, and higher edge spins cannot
produce an invariant network at energy <=6. A winding loop is longer for
L>=5. Center parity of individual links kills the first-order block. In
particular, no three distinct squares can have all edge parities cancel.

The coefficient of kappa² in the excitation gap at this finite spatial
regulator is

    -71/840,

whereas for one isolated square the coefficient is +7/120.
The sign reversal is caused by mixing between plaquettes that share links.
The result concerns the derivative at kappa=0, not the magnitude of
finite-interaction changes after taking a spatial limit.

## Second-order computation

Use orthonormal loop states chi_p. The shared-edge adjacency A has degree
12: each square has four edges and each edge sees three other squares.
Two distinct elementary squares share at most one edge. No four distinct
squares have canceling parity, since a square could cancel at most three
of its edges using the other three squares. Thus second-order off-diagonal
terms between p and q come only from two insertions paired with p,q.

- **One square.** chi_p² = 1 + chi_(spin 1). The intermediate energies
  are 0 and 16. The vacuum shift for this insertion is -1/24. The
  relative diagonal contribution is 1/24 - 1/40 + 1/24 = 7/120.
- **Edge-disjoint pair.** Their product is an energy-12 normalized vector.
  The diagonal contribution after the vacuum subtraction and the off-diagonal
  combination of the vacuum with the product both cancel.
- **One shared edge.** Projecting its spin onto zero by Haar integration
  gives one half the fundamental character of the outer six-edge loop.
  Its squared weight is 1/4 and its energy 9. The remaining spin-one
  branch has squared weight 3/4 and energy 13. The full product norm is one
  by integrating an exclusive edge of each square. Both the added diagonal
  shift (after subtracting the corresponding vacuum shift) and the
  off-diagonal contribution are
  1/24 - (1/4)[(1/4)/3 + (3/4)/7] = -1/168.

The resulting gap matrix in the first shell is
(7/120)I - (12I+A)/168. Its lowest eigenvalue is
7/120-24/168=-71/840 since the constant coefficient vector has adjacency
eigenvalue 12, the largest possible. Bounded perturbation at fixed finite
volume justifies this second-order coefficient. We do not bound the
remainder uniformly in L.

## Discrete Wilson transfer check

At temporal coefficient beta_t let c=I_2(beta_t)/I_1(beta_t),
u=I_3(beta_t)/I_1(beta_t), and r=c^4. The transfer multiplies the electric
convolution on either side by exp(beta_s sum chi_p/4). Expanding and doing
the finite-shell degenerate perturbation yields a beta_s² coefficient
matrix a I + b(12 I+A) for the log vacuum-to-excitation ratio, with
f(x)=(1+x)/(1-x):

    a = [2 f(r) - f(u^4/r)]/8,
    b = [f(r) - f(c²)/4 - 3 f(c²u)/4]/8.

One way to track the constants is that an intermediate electric
eigenvalue k contributes (r+k)/(r-k) times the squared character
matrix coefficient divided by eight to the log eigenvalue of the excited
shell, before the vacuum subtraction. The channels above have electric
eigenvalues 1,u^4,c^8,c^6,c^6u, respectively.

The shared-edge coefficient b is strictly negative for every beta_t>0:
the tilted one-link Haar coordinate t has E[t]=c and
E[t²]=(1+3u)/4. The weighted average of c² and c²u is therefore
c²E[t²]>c^4. Strict monotonicity and convexity of f give the sign.
The isolated a is positive: the successive Bessel ratios decrease
with order. Indeed I_(n+1)/I_n is the mean of t under weight
exp(beta_t t)(1-t²)^(n-1/2); fold to [0,1] and write it as the mean
of t tanh(beta_t t). Increasing n reweights by a decreasing function,
so lowers that mean. Thus u<c² and a>0.

Under a_t=1/N, beta_t=N, beta_s=kappa/N the coefficient in physical
energy is (a+24b)/N. The adjacent Bessel ratios have the usual
one-dimensional Laplace limit I_n(N)/I_1(N)=1-(n²-1)/(2N)+O(N^-2)
at each fixed n, so (a+24b)/N tends to -71/840, in agreement with the
Hamiltonian calculation. The checker encloses Bessel ratios rationally
at beta_t=1,2,4,64,128 and confirms the collective sign at each. It
does not assume that the curvature alone controls any fixed beta_s
as N increases.

**Next proof question:** Can a block estimate control the shared-edge
collective sector and the higher connected terms uniformly in volume
and ultimately on the weak-isotropic trajectory? The single-square
positive shift is not a valid starting bound for that comparison.

```sh
python research/electric-plaquette-curvature/check.py
```
