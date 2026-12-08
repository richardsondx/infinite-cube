# Fine-grid transport and vacuum audit

This pass fixes three instrument problems: a restart rule that could get easier
as errors grew, diagnostics on the mean action rather than the actual lagged
observable, and confusing a periodic simulation with vacuum data.
It does not prove or disprove four-dimensional Yang–Mills.

## What changed before sampling

- Freeze the original zero-momentum orientation vector, the target beta 2.46,
  loop side 1, spatial period 2, and time lag 1/2. Vary only the replica ladder in
  two independent pilot batches; choose by measured transport. Freeze both
  the ladder and a pilot centering constant before new holdouts. No pilot chain
  contributes to a reported holdout quotient.
- Keep physical lags and Markov-update index separate. At each target
  configuration track the direct lag-zero variance, the lagged pairing, and
  their contrast before pooling time origins; array axes are saved configurations
  and independent chains, not the periodic time origins within one configuration.
  The descriptive diagnostic center is frozen from the pilot. Its bias on
  even the stationary contrast is -(1-q)|mu-c|², where c is the frozen center
  and mu the true mean. Reported point estimates instead remove cross-chain
  mean products separately; the pilot center is used only for diagnostics.
- Check split rank/folded Rhat for these measured quantities, split early/late
  drift, initialization sensitivity, reference resolution, and replica
  round trips **after** warmup. Require a maximum ratio error and a fixed
  two-restart agreement margin. These gates are heuristics, not confidence
  intervals, and even genuine round trips only certify traversal of the chosen
  ladder, not exploration of hidden physical sectors.
- The optional compiled SU(2) engine speeds this sampling up without changing
  the target finite Wilson law. Tests compare its weighted staples and
  square observables against NumPy. Building it requires a POSIX environment
  with a C++17 compiler; the NumPy sampler remains available elsewhere.
  No reproducibility claim is made across different C++ random-distribution implementations.

```sh
python research/fine-transport/run.py local-results/fine-pairs \
  --pilot-burn 40 --pilot-keep 80 --burn 216 --keep 112 --thin 2 --chains 6 --jobs 6
python research/fine-transport/run.py local-results/period-double \
  --period-double --ladder narrow \
  --pilot-burn 40 --pilot-keep 80 --burn 216 --keep 112 --thin 2 --chains 6 --jobs 6
python research/fine-transport/run.py local-results/larger-spatial \
  --spatial-sites 10 --ladder narrow \
  --pilot-burn 40 --pilot-keep 80 --burn 216 --keep 112 --thin 2 --chains 6 --jobs 6
python research/fine-transport/run.py local-results/dense-transport-pilot \
  --period-double --ladder dense --pilot-only --pilot-burn 40 --pilot-keep 180 --jobs 3
python infinite_cube.py vacuum-audit --control
python research/fine-transport/electric_vacuum.py
```

## Exact periodic-to-vacuum gap in the instrument

A thermal ring might look mixed even though its Monte Carlo chains agree.
One cannot infer the selected vacuum from a finite collection of periodic
correlators alone. Our exact transfer control constructs two models with
the same partition functions and **all words in the measured probe**
at periods 2, 3 and 5, but unequal selected-vacuum lag-one covariance
(1/2 versus 0). The control tests selected probe identification, not
a difference of true energy gaps, and the models are not Wilson theories.

Construction: for the chosen periods m, take
Q(z)=prod_m(1-b^m z)=sum_j a_j z^j, b>=2.
Make |a_j| two-state blocks with transfer b^(-j) R, where R has eigenvalues
1 and 1/2 and a symmetric positive matrix in the coordinate basis.
Assign the multiplication probe diag(1,-1) to positive-coefficient blocks
and identity to negative ones. In the other model swap the assignments.
At period m the difference in any probe-word trace factors as
Q(b^(-m)) times the difference of two fixed internal traces, so it is zero.
The unique top block has a different probe in the two models, giving
different vacuum covariance. A small common strictly positive rank-one
perturbation also preserves arbitrarily close finite data by continuity.

A conditional finite-volume repair does not assume the gap. On the actual
projected transfer Hilbert space let P_m = Z_(2m)/Z_m² be the Gibbs state's
purity. Since P_m cannot exceed its largest eigenweight, rigorous lower
bounds on P_L and P_(L-j) bound the excited tail for a period-L insertion
at lag j. With operator sup norm at most M, let e=1−P_L^lower.
An upper connected-covariance error at lag j is

    M² [5e + 1/P_(L-j)^lower − 1],

and the corresponding zero-lag bound is 6 M² e. The estimate splits the
long propagation arc into its vacuum and excited contributions, and
includes the thermal-versus-vacuum centering error. The CLI propagates
these independent enclosures to the signed contrast. It refuses an ordinary
simulation report and never labels a single finite probe a mass-gap certificate.

`vacuum-audit --seam MANIFEST` is an arithmetic route to a purity lower
bound: independently enclose the expectation differences in an
interpolation between separately closed and joined rings. With common
measure and affine score interpolation, the derivative of log partition
is monotone (its derivative is score variance); left/right rectangle sums
enclose the log partition ratio. The manifest kind is
`externally-enclosed-seam-response`; its nodes are
`[theta, response_lower, response_upper]` from 0 to 1. This helper does
not implement the projected Wilson seam integrals or certify Monte Carlo means.

We also ran the purity gate end-to-end on the **actual solvable Wilson
single square** at zero spatial coupling (not the full isotropic lattice).
Its exact character transfer spectrum is [(I_n(beta)/I_1(beta))^4] for
dimensions n>=1. The normalized trace couples adjacent dimensions with
matrix element 1/2. These give projected periodic trace sums.
Every omitted spin in the trace is bounded by a geometric tail using the
Bessel-series termwise inequality I_(n+1)/I_n <= beta/[2(n+1)].
At beta_t=4, eight time steps and lag one, the resulting certified
finite-vacuum contrast is in [.0155840,.0156564], containing the analytic
value .0156221. This validates the gate with actual
projected lattice quantities, not its difficult isotropic inputs.

There is a genuine scaling limitation: independent tensor products of
gapped transfers can have purity tending to zero exponentially with
the number of factors at fixed period. So a globally near-pure thermal
state is sufficient but not necessary for a gap. A scalable alternative
would be a rigorously uniform, **local** boundary-to-observable
comparison after integrating spectator links; a heuristic period
doubling test does not establish such a comparison.

## Recorded experiments

| Comparison | Shape | Holdout ratios | Lag-contrast Rhat | Gate |
|---|---|---|---|---|
| fixed geometry | 16 × 8 × 8 × 8 | 0.0305 / 0.0221 | 1.001 / 1.004 | diagnostic agreement |
| double temporal period | 32 × 8 × 8 × 8 | 0.0193 / 0.0286 | 1.006 / 1.003 | ungraded |
| larger spatial volume | 16 × 10 × 10 × 10 | 0.0366 / 0.0334 | 1.005 / 1.007 | ungraded |

At fixed fine geometry the original frozen pattern stayed small in two
independent, transport-gated holdouts. It is no longer a strong slow-mode
candidate in that finite setting. The longer-time and larger-space
ratios also looked small, but **both larger-geometry holdout pairs
failed**: there were no post-warmup round trips with the narrow ladder.
The lagged-contrast Rhat values alone would have let these through.
An independent nine-rung longer-time pilot kept the same endpoint
couplings and raised the minimum adjacent swap acceptance to about
0.303, from about 0.09–0.10 in the six-rung holdouts, but still produced
no post-warmup round trip at this pilot budget. It is an instrument-tuning
result, not a valid period trend. In particular, edge overlap and global
traversal are different requirements.

**Next decisive step:** independently enclose a projected joined/separate
seam ratio or a local boundary-to-word comparison on an interacting
Wilson block. Validate that bound on an anchored positive-time form
before demanding it on a growing matched family. The next numerical
sampling rung can increase transport length, but no Monte Carlo-only
pass can substitute for that proof input.
