# What the coarse midpoint loses

This refines the [doubled-period certificate](README.md). It quantifies
what a coarse bridge must account for before its statistic can certify an
all-state contraction. It does not bound a tuned Wilson sequence.

Let $p_x$ denote the full physical midpoint law given endpoint orbit $x$
in the $t$-periodic Wilson cylinder. Let $X,Y$ be independent draws from the
periodic endpoint distribution. Write $h^2(P,Q)=1-B(P,Q)$ for squared
Hellinger distance, with $B$ the affinity. For any measurable projection
$z\mapsto c$ of the midpoint, disintegration gives
$$
 h^2(p_x,p_y)=h^2(p_x^c,p_y^c)
 +\int \sqrt{p_x^c(c)p_y^c(c)}\,
    h^2(p_x(\cdot\mid c),p_y(\cdot\mid c))\,dc.
$$
Choose a common dominating measure on coarse midpoints and on conditional
fibers. Where either coarse density vanishes the integrand is zero.
Iterating this identity on nested projections gives the coarse deficit
plus a **sum of nonnegative discarded-memory terms**. Even an exact
coarse computation can overlook a slow sector.

Suppose a coarse emulator $\tilde p_{f(x)}$ uses only a projected endpoint.
Let $M=\mathbb E h^2(p_X^c,\tilde p_{f(X)})$ bound its closure error on
the true endpoint law. Let $\tilde D$ be the emulator's mean pair deficit
on the same pushed-forward law. In the Hilbert space of square-root
densities the mean squared Hellinger distance of independent pairs equals
$\mathbb E\|g_X-\mathbb E g_X\|^2$, where $g_X=\sqrt{p_X^c}$.
Centering is an orthogonal projection in the endpoint variable. The
triangle inequality then gives
$$
\sqrt{\mathbb E h^2(p_X^c,p_Y^c)}
 \le \sqrt{\tilde D}+\sqrt{2M}.
$$
If the emulator draws endpoints from a law within total variation distance
$v$ of the true pushed-forward law, add $2v-v^2$ to its pair deficit
before applying this inequality, by product coupling. The discarded
terms still belong to the actual Wilson law.

Thus upper bounds $\overline D,\overline M,\overline C_j$ give
$$
D_{\mathrm{fine}}\le
(\sqrt{\overline D}+\sqrt{2\overline M})^2+\sum_j\overline C_j ,
$$
including any endpoint-law correction in $\overline D$. Use
$P\ge(1-D_{\mathrm{fine}})^2$ and then the sharp purity cutoff from the
main note. For half-norm contraction it suffices that
$D_{\mathrm{fine}}<1-\sqrt{5}/3$, controlled on the actual tuned family
at the same physical size and time lag.

## Exact obstruction to keeping only the coarse answer

Take a strictly positive two-state half-cylinder kernel with diagonal
entries 1 and off-diagonal entries $s=1/100$. Forget the midpoint bit.
The coarse deficit is zero, whereas the fine affinity on different
endpoints is $2s/(1+s^2)$. Full purity is
$(1+(2s/(1+s^2))^2)/2<5/9$. This is an exact positive-kernel control,
not a Wilson counterexample. Several small losses can also fail if
their sum is not bounded.

Run `python research/doubled-period/fiber_budget.py` for the controls.
The arithmetic rounds square roots up. It checks input budgets, not
whether a tuned Wilson sampler has certified them.

**Remaining calculation:** Bound the summed conditional fiber deficits
of released, gauge-matched Wilson midpoints at fixed physical lag, and
bound the endpoint-emulator error if using such an emulator. A
pointwise pinned-block estimate or a fitted coarse scatter plot does
not provide that bound.
