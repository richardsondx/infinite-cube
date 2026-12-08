# Phase filtering without assuming a gap

**Result.** A trace-based ground projection can have a polynomial error bound without a mass gap. We derived the exact normalized error reserve for one selected contrast, and tested it in the CLI. The unresolved physical input is whether the central trace value actually distinguishes the intended Wilson phase and with what numerical margin. No phase was selected numerically and no Wilson low band was certified.

In the [mixed Osterwalder–Schrader construction](https://mgubi.org/yang-mills-informalization/manuscript/main.html), let $H$ be the energy generator, $P_0$ its zero-energy projection, and $B_h(A)$ the bounded slab insertion for a fixed separated word $A$. Its ground compression $P_0 B_h(A)P_0$ is multiplication by the function $a(\xi)$ in the commutative phase algebra. This is the central phase value, not a gauge-fixed lattice configuration. See the manuscript's Lemma 17.1 and the [assessment's phase/compression discussion](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf#page=26).

## A non-circular projection estimate for one stress-trace seed

Use a positive-time smeared stress trace, centered with respect to the **mixture**, as a seed $v$ in the mixed Hilbert space. Let $v_t=e^{-tH}v$ and $w=P_0v$. Alternate centers change the zero-energy component only. The projection error has the exact expression
$$
\|v_t-w\|^2=C_v(2t)-\lim_{s\to\infty}C_v(s).
$$
If the documented conserved tensor and positive spin-zero spectral measure are used in the mixed reconstruction as in the [Ward two-point estimate](../long-time-trace/ward-infrared.md), that estimate applies to the positive-energy part of this seed. The zero four-momentum contribution is removed by $I-P_0$. Its low-energy distribution is $o(E^6)$, hence $\|v_t-w\|=o(t^{-3})$ by the Laplace transform, **without** assuming a gap. This is specific to a conserved trace seed (or an independently controlled vector). It does not give the same bound for a product of arbitrary central filters or an operator-norm bound on $e^{-tH}-P_0$.

This gives an initial test for phase discrimination. With a verified absolute squared-error bound $e^2$ at finite $t$,
$$
\|w\|^2\ge \|v_t\|^2-e^2 .
$$
For a mixture-centered trace the left side is the variance of the trace's phase one-point function. A strictly positive lower bound proves that this trace distinguishes **some** phases. It still does not prove that its value singles out the desired character. Distinct phases might share that value, and a trace constant across all phases supplies no selector at all. The published positive-time trace norm does not answer this question: it includes positive-energy norm, not only the ground component. The inverse spectral moment behind the polynomial bound is finite but not numerically enclosed in the work here.

## Exact reserve for a normalized conditioned contrast

For any finite-time vector $u$ approximating its ground component $w=P_0u$, let $N=\|u\|^2$ and $e^2\ge\|u-w\|^2$. If $N>e^2$, orthogonality of $w$ and $u-w$ gives the squared overlap of the normalized vectors as $\|w\|^2/N$. Their pure-state trace distance in trace norm is $2\|u-w\|/\sqrt N$. Therefore any bounded self-adjoint contrast $B$ with $\|B\|\le M$ satisfies
$$
\left|\frac{\langle u,Bu\rangle}{N}-\frac{\langle w,Bw\rangle}{\|w\|^2}\right|
\le 2M\sqrt{e^2/N}.
$$
Only the **Hermitian part** of a real phase contrast is needed if the slab representative is not self-adjoint. For a radially weighted two-point contrast in this recipe, use a bounded slab representative on the separated supports or an independently certified form bound. The conditional center must be the mean in the same phase: the uncentered pair has an extra squared one-point term on a finite annulus, which must be subtracted (e.g. as a product of the corresponding central one-point compressions). A finite Wilson numerator must be matched to this particular operator; the error estimate alone does not identify it.

Let the exact ground selector amplitude be $g(\xi)^m$ and the target character be $\xi_*$. Suppose $|g|\le a$ outside a region $U$ containing $\xi_*$, while $|g|\ge b>a$ on a subregion of phase mass at least $p>0$. The weighted expectation with density $|g|^{2m}$ differs from the target contrast by at most its oscillation on $U$ plus $2M(a/b)^{2m}/p$. This localization error adds to the heat-projection and ordered-limit measurement errors. A finite approximation to the powered selector must itself have a validated squared projection error before the formula is used. Neither full support of the phase measure nor the existence of a central generator gives the required numerical $p$ or a bump separating the selected phase.

```sh
python research/phase-filter/check.py --control
python research/phase-filter/check.py --manifest phase-enclosures.json
```

The manifest kind is `externally-enclosed-phase-filter`. Provide exact intervals `finite_norm_squared` and `finite_numerator`, and exact upper bounds `projection_error_squared_upper`, `operator_norm_upper`, and optionally `other_absolute_error_upper`. A selector object adds `contrast_oscillation_upper`, `outside_amplitude_upper`, `inside_amplitude_lower`, `subregion_phase_mass_lower`, and integer `power`. Without the selector the checker only returns a weighted-ground interval. The exact two-phase control validates both behavior and rejection of a possibly zero denominator.

**Next decision:** enclose two separated mixed trace correlations sufficiently accurately to test nonconstant central trace expectation, with an explicit projection-tail constant. If this seed cannot distinguish the target phase, use another central observable rather than increasing the trace filtering time. In either case the actual selected annulus contrast remains to be measured or bounded. A negative contrast at one threshold would upper-bound the gap in that one construction; it would not settle the existential Clay problem.
