# A surviving selected trace packet

**Result:** using the radial short-distance law in the [independent assessment, Theorem 7.1](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf#page=10), a renormalized local centered stress-trace packet has a positive reflected norm and passes a strict fixed-time spectral-defect check on the same selected continuum witness. This verifies a single short-time packet, not a mass gap. No new finite Wilson simulation, rate of convergence, or replica/phase matching is claimed.

## The failure this replaces

The [bare-square control](../paired-future/README.md) passes at the cutoff but has an equal-time variance incompatible with its limiting overlaps at positive time. Here we use the actual renormalized centered trace $\Theta$ of the assessed selected phase and construct the state by reflection at positive time. No coincident insertion or unrenormalized fixed-perimeter loop enters either norm.

## Packet and rational certificate

Choose any nonnegative smooth function of integral one supported in $1<t<9/8$, $|x|<1/8$ in spacetime, and rescale it as $f_\epsilon(z)=\epsilon^{-4}f(z/\epsilon)$. Fix a sufficiently small **physical** $\epsilon>0$, independent of any lattice cutoff. Let $v_\epsilon$ be the reflected Hilbert-space state of $\Theta(f_\epsilon)$ in the selected witness. The centered trace removes the vacuum one-point term. The reflected two-point form for $C(s)=\langle v_\epsilon,e^{-sH}v_\epsilon\rangle$ pairs negative and positive insertion times. Distances divided by $\epsilon$ are in $[2,5/2]$ at $s=0$ and $[4,5]$ at $s=2\epsilon$.

The assessed radial law is $K_\Theta(r)\sim A/[r^8\log^2(1/r)]$ with $A>0$. On $d\in[2,5]$, the rescaled kernel $\epsilon^8\log^2(1/\epsilon)K_\Theta(\epsilon d)/A$ converges uniformly to $d^{-8}$. This follows from the ordinary radial limit and uniform convergence of the log ratio on this compact range. Thus for every sufficiently small fixed $\epsilon$ it lies between $(3/4)d^{-8}$ and $(5/4)d^{-8}$. The positive test weights give both $G=C(0)>0$ and
$$
(3/5)(2/5)^8\ \le\ C(2\epsilon)/G\ \le\ (5/3)(5/8)^8<1/16.
$$
The strict positive lower bound at lag $2\epsilon$ distinguishes this state from the collapsed bare square. On the same selected witness, let $T=e^{-\epsilon H}$. The spectral-defect form $D=G-\|Tv_\epsilon\|^2$ then satisfies $D\ge(15/16)G$. This is the reconstructed-semigroup counterpart of the paired-future inequality. The statement uses the selected-phase correlation law, not two replicas drawn from a periodic mixture. No explicit numerical cutoff on the allowed physical $\epsilon$ is obtained from the asymptotic input.

```sh
python research/selected-trace-packet/manifest.py >/tmp/selected-trace-packet.json
python infinite_cube.py paired-future --manifest /tmp/selected-trace-packet.json --delta 15/16
```

The manifest passes exact rational enclosures for the normalized form, with the nonzero norm justified analytically above. The CLI does not infer phase selection, the trace asymptotic, or any finite-regulator law from the input.

## The next adaptive decision: check the same packet after long time filtering

The short-time result is ultraviolet, and does not constrain the lower spectral edge. As a countercheck, start with a positive generalized-free scalar mass measure with high-mass density proportional to $s^2/\log^2(s)$ in squared mass $s\ge e^2$. Its four-dimensional short-distance kernel is of the same form (rescale $m\mapsto mr$ in the positive massive propagator integral), while it has a positive mass floor. Adding summable positive mass weights at $s_j\downarrow0$ keeps the same leading law: the added component is bounded by its total weight times the massless $O(r^{-2})$ propagator. The modified theory is gapless. These are scalar spectral controls, not Yang–Mills constructions. The short-distance renormalized packet test alone cannot tell them apart.

Hold the original physical packet fixed and use $v_n=T^n v_\epsilon$. The checker should compare
$$
1-\frac{C(2(n+1)\epsilon)}{C(2n\epsilon)}
$$
on these increasingly low-energy-filtered versions, with certified positive denominators on the same witness. For a positive spectral measure the ratio is nondecreasing (Cauchy–Schwarz on consecutive moments) and tends to the supremum of the support of $T^2$ in this vector. Therefore an all-depth uniform lower margin puts an energy floor on this packet's spectrum; ratios approaching one can instead certify low positive-energy support if the absolute moments and phase identification are controlled. A finite number of positive margins cannot bound the remaining tail. The next proof-grade problem is control at long physical times for this **same** matched trace, across the ordered Wilson limits. Even a trace-sector gap needs a separate argument for the full physical state space. [Clay's statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf).
