# Finite-time upper bound for phase correlations

**Status: proved spectral bound; exact mathematical controls; no matched Wilson measurement.** This note gives a way to bound one phase statistic. It does not establish a mass gap in any continuum Yang–Mills phase.

## What the bound measures

The [candidate continuum reconstruction, §17.1, Lemma 17.1 and (17.1)](https://mgubi.org/yang-mills-informalization/manuscript/main.html#compression-and-phases) expresses phase averages through compression onto the mixed theory's zero-energy space. If a separated, reflected packet $w$ has phase value $g(\xi)$ and represents the mixed Osterwalder–Schrader vector $w$, that compression gives
$
B=\int |g(\xi)|^2\,d\nu(\xi)=\|P_0 w\|^2,
$
where $P_0$ projects onto the **entire** zero-energy space and $\nu$ is the phase measure. This uses the manuscript's reconstruction as an input; the spectral inequality below is independent of that manuscript.

For the fixed-time decay test one can take $w$ to be the four-lag packet for $g(\xi)=\langle v_\xi,(I-T_\xi)^2(T_\xi-qI)v_\xi\rangle$, where $T_\xi=e^{-tH_\xi}$ at fixed physical $t>0$ and $0<q<1$. In increasing lag order the coefficients are $(-q,1+2q,-2-q,1)$. Separate the reflected preparations even at internal lag zero. The outer spacer $s$ below is independent of this internal lag $t$.

## The bound

Let $H\ge0$ be the mixed theory's self-adjoint time-translation generator and $s>0$. Write
$
K=e^{-sH},\qquad x=e^{-sH/2}w,\qquad
m_j=\langle x,K^jx\rangle=\langle w,e^{-(j+1)sH}w\rangle.
$
For any real polynomial $p$ satisfying $p(1)=1$,
$
B\le \|p(K)x\|^2.
$
Indeed $P_0p(K)x=P_0w$. Its orthogonal complement contributes a nonnegative squared norm.

Take $p(z)=1-\alpha(1-z)$. Then
$
B\le m_0-2\alpha(m_0-m_1)+\alpha^2(m_0-2m_1+m_2).
$
For exact inputs, if $D=m_0-2m_1+m_2>0$, choose $\alpha=(m_0-m_1)/D$; the resulting upper bound is $m_0-(m_0-m_1)^2/D$. If $D=0$, then $(I-K)x=0$, so $B=m_0$. With uncertain inputs, freeze a candidate $\alpha$ and bound the signed expression directly with certified errors; do not divide by a denominator whose enclosure contains zero. The choice $\alpha=1$ recovers the raw longest-spacing upper bound $m_2$.

For $p(z)=\sum_{i=0}^d c_i z^i$, the upper bound is $\sum_{i,j}c_ic_jm_{i+j}$ with $\sum_i c_i=1$. Optimizing over nested degrees yields nonincreasing upper bounds converging to $B$ with exact data: the permissible sequence $p(z)=z^d$ converges spectrally to $P_0$. This gives no rate uniform in $w$ or in the spectrum.

## Exact controls

**Tightening.** Use a two-point vector spectral measure for $K$ with weights $1/4$ at $1$ and $3/4$ at $1/2$, for the vector $x$. Then $(m_0,m_1,m_2)=(1,5/8,7/16)$. The choice $\alpha=2$ cancels the second point exactly and returns $B=1/4$. It needs no information about $H$ outside this control.

**Failure of finite exact identification.** For any integer $n\ge2$, put nodes $z_j=1-j/(n+1)$ for $0\le j\le n$. Make one probability measure from the even $j$ and another from the odd $j$, with weights $\binom{n}{j}/2^{n-1}$ in each. Their moments agree from degree $0$ through $n-1$: the difference is an $n$th finite difference of a polynomial of smaller degree. The even measure has mass $2^{1-n}$ at $1$; the odd measure has none. All nodes are positive, so both controls are realizable by nonnegative finite Hamiltonians with $K=e^{-sH}$. At $n=3$ the two measures give $(1,5/8,7/16)$, but one has zero mass at $1$. Thus a tight upper bound for one possible spectrum is not a certified lower bound across spectra consistent with the same data.

## First Wilson input still needed

1. Freeze a registered separated packet, its smears and renormalization, physical internal lag $t$, and physical outer spacer $s$.
2. Enclose the three **matched mixed-continuum** reflected correlations at $s,2s,3s$ by taking the prescribed mesh and volume limits. Expand both packets with the same coefficients and keep certified error bounds on the signed combination. A finite periodic trace is not by itself the reconstructed positive-time pairing.
3. Apply the upper bound to that packet. A single unsigned second moment cannot settle the sign for a phase or show that one phase passes the decay test for every state in a dense family. The all-state step and the [Clay claim](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) remain open.

See also [the spectral ledger](../spectral-ledger/README.md) for the separate all-state criterion.
