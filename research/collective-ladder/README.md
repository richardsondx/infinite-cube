# Does the original slow collective pattern survive?

This ladder freezes **exactly** the zero-momentum orientation vector from
the first `collective-study` pilot: normalized coefficients proportional
to (.8008507, .4735328, .3666127). None of the new runs can choose a new
target or direction. The original held-out quotient was .985, but its
hot/cold starts disagreed strongly. We test that specific observation.

1. Validate proof and disproof gates on exact known controls. A gapped
   diagonal model bounds all positive generating sums at z=3/2 by 19/20.
   In a gapless model the explicit lambda_n approaching 1 yields positive
   signed witnesses at a sequence of thresholds. The exact finite-moment
   twins demonstrate why a finite observed list cannot settle either
   full claim for an unknown theory. A separate exact thermal example
   returns 0.996 at short period and 0.500 at long period although its
   selected-vacuum ratio is exactly 1/2. The short-period value comes
   from transitions between nearby excited levels, not a low vacuum excitation.
2. Replace slow local proposals by a distinct Wilson update kernel.
   The SU(2) heat bath samples the conditional link exactly in law:
   a staple sum is norm times an SU(2) matrix, so rotate it out. For
   tilt b, the axial coordinate has density proportional to
   exp(bt) sqrt(1-t²). At large b use Gamma(3/2,1) for b(1-t)
   and a bounded rejection correction. At small b use Haar rejection.
   This makes each conditional update correct in law; it does not
   certify a finite warmup. Validate sampled t against the Bessel ratio.
3. Use two independent batches of hybrid hot/cold starts at the coarse
   grid. Require wall and action to each have rank/folded split Rhat ≤1.05,
   reject large hot/cold or early/late differences, and require a resolved
   ratio. Two qualifying batches must also agree under the declared
   tolerance. These are conservative workflow gates, not calibrated
   confidence statements or a proof of exact equilibration. See the
   [Rhat diagnostic](https://sites.stat.columbia.edu/gelman/research/published/Vehtari_etal_2020_rhat_ess.pdf).
4. If ordinary heat bath fails these gates, test temperature swaps
   with the product of finite Wilson laws as invariant distribution.
   Target beta stays unchanged. An independent fine scout can check
   the pipeline while the coarse gate remains open, but cannot count
   as comparable refinement evidence.
5. If both coarse and fine restart gates pass, compare the same physical
   loop side 1, lag 1/2, and torus 4×2×2×2. The spacings are 1/2 and 1/4,
   giving loop sides 2 and 4 in cells. Bare beta 2.20 and 2.46 are nominal
   test points, not a calibrated continuum trajectory.
6. Do not grade a Clay claim from these runs. The observable has one
   finite selected direction, the measure is periodic in time, and the
   continuum limit and its identification are not proved. The separate
   ledger, matching and dense-sector criteria still apply.

## Commands

```sh
python research/collective-ladder/proof_disproof_controls.py
OPENBLAS_NUM_THREADS=1 python research/collective-ladder/run.py local-results/coarse-ladder --jobs 4
OPENBLAS_NUM_THREADS=1 python research/collective-ladder/run.py local-results/extended-ladder --jobs 6 --coarse-burns 640 --coarse-retain 256 --coarse-chains 8 --fine-burn 512 --fine-chains 8 --fine-retain 128
OPENBLAS_NUM_THREADS=1 python research/collective-ladder/run.py local-results/tempered-ladder --jobs 4 --coarse-burns 96 --coarse-retain 96 --coarse-chains 8 --thin 2 --temper-coarse --fine-burn 192 --fine-chains 8 --fine-retain 96
OPENBLAS_NUM_THREADS=1 python research/collective-ladder/run.py local-results/fine-scout --jobs 4 --fine-scout-only --fine-burn 72 --fine-chains 8 --fine-retain 32 --thin 3
```

## Why a diagnostic gate is not a proof certificate

At isotropic beta each SU(2) conditional density is at least exp(-12 beta)
times Haar because the tilt is at most 6 beta. One full systematic sweep
therefore has a probability minorization against product Haar
exp(-48 beta V) with V the number of spacetime sites. This gives a valid
finite mixing upper bound, but certifying 1% total-variation error by
inverting it on even the coarse grid would require on the order of
10^23482 sweeps. A practically useful rigorous error bound must exploit
much more structure. We do not substitute Rhat for it.

## Results

| Stage and batch | Held-out ratio | Wall Rhat | Action Rhat | Gate |
|---|---:|---:|---:|---|
| ordinary reruns: coarse-A (128 burn sweeps) | 0.041 | 1.001 | 1.042 | pass |
| ordinary reruns: coarse-A (384 burn sweeps) | 0.013 | 0.999 | 1.068 | ungraded |
| ordinary reruns: coarse-B (128 burn sweeps) | 0.045 | 1.003 | 1.178 | ungraded |
| ordinary reruns: coarse-B (384 burn sweeps) | 0.032 | 1.005 | 1.114 | ungraded |
| ordinary longer restart: coarse-A (640 burn sweeps) | 0.046 | 1.006 | 1.176 | ungraded |
| ordinary longer restart: coarse-B (640 burn sweeps) | 0.026 | 1.000 | 1.145 | ungraded |
| fine scout: fine-A (72 burn sweeps) | 0.830 | 2.169 | 1.940 | ungraded |
| comparison ladder: coarse-A (96 burn sweeps) | 0.038 | 1.005 | 1.007 | pass |
| comparison ladder: coarse-B (96 burn sweeps) | 0.031 | 1.001 | 1.002 | pass |
| comparison ladder: fine-A (192 burn sweeps) | unresolved | 1.892 | 1.800 | ungraded |
| comparison ladder: fine-B (192 burn sweeps) | 0.667 | 2.245 | 1.693 | ungraded |

The tempered coarse replicas both passed the declared heuristic gate
and their frozen ratios differed by about .00625. The former .985 signal
did not reproduce on the coarse grid. The fine scout and both fine
restarts failed the convergence checks; in one of the longer runs the
reference was unresolved. The proper ladder result is **ungraded
refinement**, not a trend. The full figures and seed IDs are in
`results.json`. The exact finite thermal example is an additional
independent reason not to label the numerical ratios as vacuum spectra.

A future `--temper-fine` rung keeps the target beta unchanged but narrows
neighboring coupling steps by the square root of the volume ratio.
The code now additionally logs raw lag-contrast diagnostics and counts
target-to-lower-coupling-to-target round trips. Those extra diagnostics
were added after the published campaign; they are not evidence that
the recorded fine runs equilibrated. Neither the new sampler nor a
diagnostic pass certifies a selected continuum transfer or excludes
omitted slow directions.
