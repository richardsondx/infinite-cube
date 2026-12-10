# What the coarse midpoint loses

This is a refinement of the [doubled-period certificate](README.md),
not a bound on a tuned Wilson sequence. It quantifies which *fine*
information a coarse bridge must account for before its statistic
can certify an all-state contraction.

Let (p_x) be the full physical midpoint law given an endpoint orbit (x)
of the (t)-periodic Wilson cylinder. Let (X,Y) be independent draws
from the same periodic endpoint distribution. Write (h^2(P,Q)=1-B(P,Q))
for squared Hellinger distance, where (B) is the affinity.
For a measurable midpoint projection (zmapsto c) with conditional laws
on the fibers, disintegration gives the exact decomposition
[
h^2(p_x,p_y) = h^2(p_x^c,p_y^c)
+ int sqrt{p_x^c(c)p_y^c(c)},
          h^2(p_x(cdotmid c),p_y(cdotmid c)),dc .
]
Choose a common dominating measure on coarse midpoints and on the
conditional fibers. Where either coarse density is zero the term is zero,
irrespective of the version of the conditional law there. Applying this
successively to nested projections decomposes the mean full deficit into
a mean coarse deficit plus a **sum of nonnegative discarded-memory terms**.
Coarse fidelity alone is therefore optimistically biased for this purpose.
A disconnected or unobserved slow sector can make the total error large even
if the coarse computation is exact.

Suppose a coarse emulator (	ilde p_{f(x)}) uses only a projected endpoint.
Let (M=mathbb E h^2(p_X^c,	ilde p_{f(X)})) bound the closure error on
the true endpoint law. Let (	ilde D) be the emulator's mean pair deficit
on that same pushed-forward endpoint law. In the Hilbert space of
square-root densities, the mean squared Hellinger distance of independent
pairs equals (mathbb E|g_X-mathbb E g_X|^2), with (g_X=sqrt{p_X^c}).
Centering is an orthogonal projection in the endpoint variable.
The triangle inequality therefore gives
[
sqrt{mathbb E h^2(p_X^c,p_Y^c)}le sqrt{	ilde D}+sqrt{2M}.
]
If the emulator instead averages endpoints drawn from a law within TV
distance (v) of the true pushed-forward law, add (2v-v^2) to its pair
deficit before using the inequality (product coupling and a bounded
pair test). The fiber terms still belong to the actual Wilson law.

Thus bounds (overline D,overline M) and (overline C_j) suffice for
[
D_{m fine}le(sqrt{overline D}+sqrt{2overline M})^2+sum_joverline C_j
]
with endpoint-law correction included in (overline D).
Use (Pge(1-D_{m fine})^2) for (0le D_{m fine}le1), then apply
the sharp purity cutoff in the main note. For (q=1/2), it suffices to
bound (D_{m fine}<1-sqrt{5}/3), with all quantities controlled on
one actual tuned family at the same physical size and lag.

## Exact obstruction to just keeping the coarse answer

Take a strictly positive two-state half-cylinder kernel with diagonal
entries 1 and off-diagonal entries (s=1/100). Forget the midpoint bit.
The coarse deficit is exactly zero, but the fine affinity on different
endpoints is (2s/(1+s^2)). The full purity is only
((1+(2s/(1+s^2))^2)/2<5/9). This is an exact positive-kernel control,
not a Wilson counterexample. It catches a checker that treats omitted
fiber contributions as zero without proof. Finite refinements with many
small losses can also fail if their sum is not bounded.

Run `python research/doubled-period/fiber_budget.py` for the controls.
The arithmetic rounds square roots *up*. It checks an input budget,
not whether a tuned Wilson simulator has certified the input.

**Remaining calculation.** Prove a bound on the summed conditional
fiber deficits for released, gauge-matched Wilson midpoints at fixed
physical lag, plus the endpoint-emulator error if such an emulator is used.
Neither a pointwise pinned-block estimate nor a fitted coarse scatter plot
gives that bound. No tuned physical-box result is asserted.
