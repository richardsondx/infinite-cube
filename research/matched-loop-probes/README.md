# Matched-loop campaign and three proof gates

Neither a proof nor a disproof of the Clay problem. This campaign separates
the numerical experiment, the proof estimate, and the disproof test.

## 1. Frozen-direction replication

At the original smoke-test couplings and two meshes, freeze the same
three-feature direction selected from the original training half. Evaluate
it on the original holdout and all chains from three wholly fresh seed
batches. No optimizing the direction or threshold on the fresh batches.

| Batch | Chains per grid | Coarse ratio | Fine ratio | Result at q = .75 |
|---|---:|---:|---:|---|
| Original holdout | 4 | .587 | .814 | Both inconclusive |
| More chains | 16 | .475 | .311 | Both empirically below |
| Longer burn | 24 | .182 | .073 | Both empirically below |
| Independent repeat | 24 | .061 | .133 | Both empirically below |

The estimated contrast's descriptive whole-chain jackknife range excludes
zero on the positive side in all six fresh-batch cells. But the mesh ordering
reverses, and the original estimates change substantially with the sampling
protocol. We do not know a bound on equilibration error, a calibrated
interaction scale, or a vacuum/volume correction. These are observations
on one direction, not a matrix certificate or continuum evidence.

Run from the repository root:

```sh
python research/matched-loop-probes/campaign.py local-results/frozen-campaign
python research/matched-loop-probes/check.py
```

## 2. Proof: use a positive good-path expression

Let J(dx,dy) be the stationary reversible joint endpoint law at the fixed
physical time, and J_G its restriction to a time-reversal-invariant path
event G. Write D(F) = 1/2 int |F(x)-F(y)|² J(dx,dy) and likewise D_G
using J_G. Positivity of the squared difference gives D_G <= D. If
Pr(not G | x,y) <= p uniformly, then (1-p)D <= D_G <= D. Thus a lower bound
D_G >= delta G0 on excited states gives the same lower bound for D, with
no *additive* rough-event penalty. Both the marginal and correlation terms
must be restricted to G; using the ordinary marginal with the restricted
correlation can give a false improvement (the exact checker gives 5/8
in place of a true 1/2 and a restricted 3/8).

There is a separate local source of nonnegative variance in the SU(2)
Wilson law. Condition on the two neighboring time slices and all but
an independent checkerboard set of midpoint links, no two in any
incident plaquette. Their conditional law factors into individually tilted
unit-quaternion laws. For word combinations in which each free link occurs
at most once per term, expand the dependence in centered quaternions.
Different support sets are orthogonal by conditional independence; the
conditional variance is a sum of positive tensor covariance terms. The
Markov property and the law of total variance lower-bound the ordinary
Dirichlet defect at a symmetric lag by this midpoint variance. Private
hinges give a coefficient-level estimate on long loops without a perimeter
loss. But the smallest single-link covariance can scale as the inverse
square of the tilt (the radial component in a strong tilt), and the
coefficient norm is not the physical Gram norm. The smallest unresolved
test is the **relative tangential or collective variance** of matched
loop words on Wilson blocks at refined spacing. No cutoff-uniform
contraction follows here.

## 3. Disproof: reject slow directions that vanish in the limit

In a selected continuum theory write T = exp(-tau H), q = exp(-tau gamma).
The bounded self-adjoint form (I-T)^2(T-qI) is positive on the band
0<E<gamma, vanishes on the vacuum (including a degenerate vacuum if present),
and is nonpositive on the remainder. The band is nonempty iff some vector
in a dense family of physical words has strictly positive expectation:
approximate any nonzero vector in the open spectral band in Hilbert norm.

The form uses four moments, with coefficients (-q,1+2q,-2-q,1). A positive
claim based on approximate moments must have a margin larger than the
sum of the four rigorous absolute errors times these coefficient magnitudes.
The checker exhibits two individually unit-norm probes whose difference
becomes null in the limit. Their exact finite-cutoff generalized quotient
approaches 1, but the signed margin vanishes. If an actual nonvanishing
witness were established for every gamma>0 in the same continuum realization
it would prove gaplessness of **that realization**. It would not, by itself,
exclude a different admissible gapped construction.

## 4. Statistics: distinguish a real error budget from a jackknife

For a fixed bounded complex feature X at time zero and Y at the later
time, take two *independent equilibrium replicas* of the joint pair.
Set u=X1-X2, w=Y1-Y2. The variable
Z=q(|u|²+|w|²)/4-Re(conj(u)w)/2 has expectation equal to the stationary
connected scalar Gram contrast. If |X|,|Y|<=M, its range has length
4M². Independent replica pairs therefore admit a finite one-sided
Hoeffding bound. Averaging all unordered pairs is the same unbiased
U-statistic; random disjoint partitions and Jensen preserve the Hoeffding
bound with floor(number_of_replicas/2) pairs. A certified total-variation
error for the whole experiment must be added to the failure probability
if the samples only approximate the required law. No such guarantee
is supplied by the current Wilson sampler. The exact two-state control
gives zero jackknife error on a frozen run with probability greater than
.99 despite a wrong mean.

This statistical gate can grade one finite frozen direction only.
Certification on a dense family and continuum construction remain
mathematical obligations.
