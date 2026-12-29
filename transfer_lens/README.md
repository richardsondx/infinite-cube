![Transfer Lens • Seven tools from Infinite Cube](banner.svg)

**Can the modes outside your measurements change the answer?** Start with two measured directions that each pass the same bound. Together they fail. Transfer Lens returns the combination that breaks the estimate.

From the repository root run

```sh
python3 -I transfer_lens/kit.py complement
python3 -I transfer_lens/kit.py soft
python3 -I transfer_lens/check.py
```

The first example charges 16/45 against an allowance of 68/225. The second finds a transfer quotient of 11/13 where either coordinate alone gives 1/2. Use `--input path.json` for your data. Results are conditional on supplied bounds. None proves a continuum gap.

| Instrument | CLI name | Question |
|---|---|---|
| Spill | leakage | How strongly do measured states couple to omitted ones? |
| Margin | complement | How large can the omitted block be? |
| Bracket | transfer | Where are the two leading eigenvalues? |
| Filter | soft | Does a combination of words exceed a proposed edge? |
| Balance | signed | What survives signed subtraction? |
| Aperture | loss | How much does spatial averaging remove? |
| Circle | circle | Does the numerical enclosure pass a solvable calibration? |

## Choose a calculation

Use Python 3.11+ with the standard library from this folder. Example JSON in each named folder is editable by copying it elsewhere. Supply integers or quoted rational numbers. Use real symmetric forms, or realify complex Hermitian matrices consistently (including multiplicities and trace). Keep an external record of source, group, phase, lag, normalization and limit stage. The CLI checks arithmetic. It cannot authenticate these hypotheses.

* **leakage** takes exact vacuum-free Gram matrices G,A,H at 0,h,2h in an independent family. Give target q and exactly one of omitted (an upper norm c<q) or trace2 (upper bound on Tr T² over the entire vacuum-free space). It solves for G⁻¹A and G⁻¹H. With P the span projection and B=(1−P)TP, the matrix of B*B is R=H−AG⁻¹A. For C=(1−P)T(1−P), Tr T² = 2 tr(G⁻¹H)−tr((G⁻¹A)²)+Tr C² by block multiplication. Subtract the first two terms together, then round the square root of the remainder upward on a 2⁻⁴⁸ grid. This bounds ‖C‖. A divergent or extensive trace can make this useless. Never substitute a projected trace. The example spends 29/50 of 83/100, leaving 1/4 and hence c≤1/2. It passes q=3/4.
* **complement** accepts G, an upper form retained for PTP, an upper form coupling2 for B*B, c and q directly. For x in the span and y outside it, bound 2 Re⟨Bx,y⟩ by ‖Bx‖²/(q−c)+(q−c)‖y‖². Thus (q−c)(qG−A)−R ≥ 0 suffices. Exact congruence checks all cancellations. A negative direction measures the shortfall of this certificate. The omitted ceiling brackets the largest affordable c by 32 bisections (q is a supremum only, null if even zero fails). The example passes each coordinate but needs c≤3/10 jointly. A failed sufficient test cannot establish soft spectrum.
* **transfer** handles the finite-rank method for the top two eigenvalues including the vacuum. Assume exact positive definite G, PSD nominal form A, operator error e in the G metric, and positive omitted addition between 0 and tail·I after embedding the positive truncation. Count negative directions of xG−A by rational congruence to count eigenvalues strictly above x, including multiplicity. Bisect, widen both ends by e and only the upper end by tail using min-max. A null ratio means no positive denominator was certified. The exclusive tail ceiling is the point where the ratio upper reaches one. This does not verify the factorization, truncation, or original pilot parameters.
* **circle** calibrates transfer on the two-dimensional SU(2) Wilson circle at m=1. Sum terms of I_k(1) from j=0 with first term 1/(2ᵏ k!) and successive ratio 1/[4(j+1)(j+1+k)]. Bound the omitted series geometrically by its first ratio. Retain k=1,2,3 with outward ratio errors. All later ratios I_k/I_1 are bounded by I_4/I_1 since I_{k+1}(1)/I_k(1) is a weighted mean of 1/[2(j+k+1)] by the positive series. With ten terms the second/first enclosure lies in (0.2390,0.2451). This is two-dimensional.
* **soft** takes an even list of nominal vacuum-removed moments M_j at jh, starting at zero, and optional uniform absolute entry radius ε. Build block Hankel G=(M_{i+j}) and A=(M_{i+j+1}). Require 0≤A≤G nominally. Negative congruence of qG−A supplies coefficients v in time-major order for the vector w formed from translated words. The guaranteed excess is vᵀ(A−qG)v−(1+q)ε‖v‖₁². Its positive part divided by 1−q bounds the **unnormalized** weight of w on (q,1] below, since the integrand λ−q is at most 1−q there and nonpositive elsewhere. The negative index of qG−A plus (1+q)ε times the matrix size times identity also lower-bounds the dimension above q by the operator error bound and min-max. The example gives 11/13 against 3/4 despite each diagonal quotient being 1/2. Absence of a witness says nothing about omitted directions. Nominal rejection does not rule out feasible matrices in the error box.
* **signed** subtracts a signed deleted interval from the same total reading with a symmetric error allowance. Preserve the original normalization and the sign. Bounds on a masked trace do not automatically bound a connected, normalized or phase-selected reading.
* **loss** uses a spatial average. At K=ceil(A√T/d) supply K real translated correlation intervals beginning at offset zero, from a centered packet. Compute 1−1/K−2Σ_{j=1}^{K−1}(K−j)C_j/(K² C_0) using both denominator endpoints and intersect with [0,1]. Exact inputs receive a Toeplitz positivity check. Intervals assume joint physical feasibility. A positive value at one time cannot establish a common η at arbitrarily late T. Stress matching, boost assumptions and transfer to the full spectrum remain separate.

## Replay a saved calculation

From the repository root run the following with a fresh scratch directory. The launch stage only prepares local files. Evidence recomputes the report and checks its input, code and documentation digests. Cleanup removes the scratch report and marker.

```sh
work=$(mktemp -d)
for action in doctor launch drive evidence cleanup; do
  python3 -I transfer_lens/kit.py leakage "$action" --work "$work" || exit 1
done
rmdir "$work"
```

Use small dense matrices. Rational elimination can grow expensive. The circle calibration uses a class-function basis on one spatial link at coupling one. The normalized eigenvalues are I_k(1)/I_1(1) for k≥1 by integrating the character against the central Wilson density with Haar weight sin²θ and integrating by parts. The vacuum is k=1. For complex realification count each complex eigenvalue twice and halve the real dimension bound with upward rounding. Use a real basis for the leading **distinct physical states** in Bracket, since duplicating the vacuum changes the second eigenvalue.
