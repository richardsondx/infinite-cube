# Paired futures: one fixed-size SU(2) packet

**Outcome.** The exact electric benchmark passed. A single bare square-loop packet on actual periodic isotropic SU(2) Wilson lattices also passes the chosen finite-lattice margin $\delta=1/4$ at finer meshes, without a simulation or a nearby-coupling interpolation. But the packet **cannot have a nonzero matched continuum state with its present norm and correlations**: its variance tends to the Haar value while its correlations tend to zero at every strictly positive physical time. This is ultraviolet loss of the bare packet, not a Wilson mass-gap estimate.

## Verifier and benchmark

For one joint law, draw the same source slice $X$ once and then draw two conditionally independent future probe vectors $F_1,F_2$. Set
$$
G=\operatorname{Cov}(F_1),\qquad
D=\tfrac12\mathbb E[(F_1-F_2)(F_1-F_2)^*]
 =\mathbb E\operatorname{Cov}(F_1\mid X).
$$
The law of total variance implies $G-D=\operatorname{Cov}(\mathbb E[F_1\mid X])$. The verifier checks $D\succeq\delta G$ on the supplied finite probe span using exact rational enclosures, not statistics from ordinary unpaired simulation. It distinguishes a rigorous comparison, a certified negative direction, and inconclusive enclosure data. In a stationary reversible vacuum transfer this test gives `||T F||²≤(1−δ)||F||²` on the tested directions; finite periodic pairing cannot silently be treated as a selected-vacuum law.

```sh
python infinite_cube.py paired-future --electric-control --beta 64 --steps 2 --edges 8 --delta 1/4
```

The centered squared half-trace of a simple loop on the product-Haar electric model is the spin-one character divided by 4. Thus $G=1/16$ and $D=G[1-(I_3/I_1)^{2\ell n}]$ for loop length $\ell$ and physical lag of $n$ steps. The command uses rational Bessel enclosures. At the displayed benchmark the lower enclosure for $D/G$ exceeds 0.866.

## Actual isotropic packet

Use the squared half-trace of a spatial square of side 1, with its base fixed, as the future probe. Set physical time lag 1, temporal period 4, spatial periods 2, and mesh $a=1/N$. The source $X$ is the entire spatial wall at time zero. Both replicas use the same exactly conditioned periodic Wilson law; the bounds below evaluate their variance **analytically**. No MCMC burn-in or vacuum conditioning claim is involved.

```sh
python research/paired-future/isotropic_packet.py --mesh 16 --beta 13/4 >/tmp/isotropic-packet.json
python infinite_cube.py paired-future --manifest /tmp/isotropic-packet.json --delta 1/4
```

| Mesh divisor | Bare isotropic coupling | Rigorous lower bound on $D/G$ (rounded down) | Verdict at $1/4$ |
|---:|---:|---:|---|
| 2 | 5/2 | 0.00000001490 | Inconclusive |
| 8 | 3 | 0.00000001621 | Inconclusive |
| 16 | 13/4 | 0.4079 | Certified |
| 32 | 7/2 | 0.9412 | Certified |
| 128 | 4 | 0.99999995 | Certified |

These are geometry and coupling inputs to an analytic finite-law certificate, not lattice simulations of those large tori. The chosen couplings are not claimed to calibrate the interacting continuum scale.

### Why a side of the square is enough

Condition on all spacetime links except the $N$ successive collinear links on one side of the future square. No plaquette contains two of these links, so their conditional laws factor. Each is a tilted unit-quaternion Haar law with tilt parameter $h\le6\beta$. Its spin-one and spin-two matrix coefficients, after a rotation of the tilt axis, have operator norm $I_3(h)/I_1(h)$ and $I_5(h)/I_1(h)$. Haar inversion leaves the norm unchanged for reversed edges. Fixed connectors are unitary. Both norms are bounded by
$$
r=\frac{6\beta}{6\beta+4}.
$$
For $h>0$, the Bessel recurrence gives $1-I_3/I_1=4I_2/(hI_1)$ and $I_5\le I_3$. To bound the first ratio, let $w_k$ be the normalized summands of the series for $I_1(h)$ and $t=I_2(h)/I_1(h)$. The series gives $t=(h/2)\mathbb E_w[1/(k+2)]$ and $\mathbb E_w k=(h/2)t$. By Jensen, $t\ge h/(4+ht)\ge h/(4+h)$, because $t$ is the mean coordinate of tilted Haar and $t\le1$. These prove the bound; at $h=0$ both nontrivial coefficients vanish.

Put $u=r^N$. For the resulting loop, $|x|\le3u$ and $|y|\le5u$ for the conditional mean characters $x=\mathbb E[\chi_1]$, $y=\mathbb E[\chi_2]$. The identities $F=(1+\chi_1)/4$ and $\chi_1^2=1+\chi_1+\chi_2$ give conditional variance $(1+x+y-x^2)/16$. Less conditioning only increases average conditional variance. The same character bounds hold for unconditional means. Thus
$$
D\ge(1-8u-9u^2)/16,\qquad
G\le\min(1/4,(1+8u)/16).
$$
For coarse meshes the verifier also uses the positive one-hinge bound $2^{-20}(1+6\beta)^{-2}\le D$. Indeed conditioning only one unpinned loop hinge gives $F=(q\cdot v)^2$ with unit $v$. For tilt $h\ge1$, radial coordinate $z=h(1-t)$ has probabilities at least $1/144,1/72$ on $[1/8,1/4]$, $[3/4,1]$ respectively. For $v$ with squared projection at least $1/2$ onto the tilt axis, the conditional radial mean has a coefficient at least $1/3$ on $t^2$ and the two squared-coordinate intervals are separated by at least $3/(8h)$. Otherwise the angular quadratic variance alone is at least $(1/45)\mathbb E(1-t^2)^2$. For $h\le1$ the Haar minorization gives a stronger bound directly. These bounds prove the stated one-hinge floor.

### Why the successful packet is rejected for continuum work

For $\beta=O(\log N)$ the spin product $u\to0$. The centered cutoff variance approaches $1/16$, while the conditional mean given any source wall at a different time approaches $1/4$, uniformly in that wall. Thus the normalized connected pairing tends to zero at **every** fixed positive physical time. The local conditional argument also holds for the infinite-time vacuum at each fixed spatial regulator: either take the periodic-time limit first there, or pin distant representative walls and remove them at that regulator. It does not require comparing relative phase means.

A nonzero vector in a reconstructed strongly continuous Euclidean semigroup cannot have those pairings: its norm at zero is the limit of its pairings at positive time as time decreases to zero. Simple centering and multiplicative rescaling cannot preserve the positive norm and fix this discontinuity. Positively time-filtering this bare vector instead loses its norm. This is a no-go for this packet and identification, not a no-go for matched renormalized local trace fields.

The next packet must pass **both** checks: nonvanishing, continuous reflected norms in the selected continuum construction and a strict paired-future margin on the same observables. Use matched time-smoothed local trace labels rather than repeating larger bare fixed-perimeter loops. The interval checker can grade the resulting forms but does not produce exact conditional Wilson samples or bound their errors.
