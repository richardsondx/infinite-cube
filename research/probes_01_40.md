# 01–40: When does energy stay exactly the same at a displayed cube face or edge?

**Convention.** The display is $u_i=(2/\pi)\arctan(x_i/\ell)$, $\ell>0$, applied to a spatial slice of infinite physical space. Let $X(u)=\ell\tan(\pi u/2)$ coordinatewise and $D_i=\partial X_i/\partial u_i$. Unless specified, energy is the integral of a nonnegative physical density or the indicated quadratic form, not screen brightness. A **control** has an exact answer or falsifier; an **open test** has a stated acceptance test, not a claimed result.

## Coordinate map and endpoints

01. **Control, inverse.** Derive $X(u)$ for $-1<u<1$, and show that neither face has a finite preimage. **Check:** $X(u(x))=x$ and $D_i=(\pi\ell/2)\sec^2(\pi u_i/2)>0$.

02. **Control, distinct signs at an edge.** Classify $x_n=(n,-n,c)$, $x_n=(-n,n,c)$, and $x_n=(n,n,c)$. **Check:** their limits are three different signed edges, each with third coordinate $u(c)$; no finite physical points are identified.

03. **Control, relative approach speed.** For $x_n=(n,n^p,0)$ with $p>0$, compute the ratio of the two face deficits. **Check:** $(1-u_2)/(1-u_1)\sim n^{1-p}$; limits are $0,1,+\infty$ for $p>1,p=1,p<1$, while the drawn edge point is unchanged.

04. **Control, residual directions.** Give two inequivalent normalized Euclidean directions approaching the same edge. **Answer:** $(n,n,0)$ and $(n,n^2,0)$ both end at $(1,1,0)$ but normalized directions tend to $(1,1,0)/\sqrt2$ and $(0,1,0)$. **Check:** a claim that cube endpoints preserve physical directions fails on this pair.

05. **Control, displayed face width.** For fixed $h>0$, compute the large-$x$ leading term of $u(x+h)-u(x)$. **Check:** the exact integral of $u'$ gives $2\ell h/(\pi x^2)(1+o(1))$; the physical width is still $h$.

06. **Control, chart-scale change.** Replace $\ell$ by $2\ell$ while keeping a state fixed. **Check:** a nonzero point changes display coordinate, but the pulled-back physical norm and energy agree exactly; pin the same $x$-state, not the same rendered $u$-profile.

07. **Control, compactness with two metrics.** Test whether the displayed sequence $u(n,0,0)$ is Cauchy in both the flat displayed metric and the physical pullback distance. **Check:** yes in the first, no in the second, since successive physical distances are $1$.

08. **Control, edge closure of the lattice.** With lattice spacing $a>0$, prove that a point of the form $(1,1,v)$, $|v|<1$, is in the coordinatewise closure of the displayed lattice iff $v=u(ak)$ for some integer $k$. **Check:** the one-dimensional image is discrete on every compact subset of $(-1,1)$.

## Metric, measure, and exact energies

09. **Control, metric tensor.** Pull back the Euclidean metric. **Check:** $g_{ij}=\delta_{ij}D_i^2$, $\sqrt{\det g}=D_1D_2D_3$, and $g^{ij}=\delta_{ij}D_i^{-2}$. A flat-cube identity tensor fails even at the center for a generic $\ell$.

10. **Control, infinite physical volume near a face.** Fix a nontrivial compact interval $J\subset(-1,1)$ and $0<\varepsilon<1$. **Check:** $\mu_g((1-\varepsilon,1)\times J^2)=\infty$ because the first-coordinate physical interval is unbounded.

11. **Control, infinite physical volume near an edge.** For $(1-\varepsilon,1)^2\times J$, show that two independent Jacobian factors diverge. **Check:** with each deficit restricted to $[\delta,\varepsilon]$, physical volume grows as a strictly positive constant times $\delta^{-2}$ as $\delta\downarrow0$.

12. **Control, energy density versus wave amplitude.** For physical density $e(x)$ and $L^2(dx)$ amplitude $f(x)$, derive their flat-$du$ representatives. **Check:** density is $J e\circ X$, amplitude is $J^{1/2}f\circ X$, where $J=\prod D_i$; using $J$ for the amplitude is not unitary.

13. **Control, mass plus gradients.** For compact smooth $f$ on physical space and $F=f\circ X$, derive the displayed quadratic form for $m^2-\Delta$. **Check:** the exact integrand is $J[m^2|F|^2+\sum_i D_i^{-2}|\partial_iF|^2]$. Equality without both weights fails for suitable compact tests.

14. **Control, exact box normalization.** Let $e=1_{[L,L+1]\times[0,1]^2}$. **Check:** the physical integral is exactly $1$ for every real $L$; the integral of the unweighted displayed indicator is $\big(u(L+1)-u(L)\big)u(1)^2$, tending to $0$.

15. **Control, exact integral near an edge.** Repeat with $e=1_{[L,L+1]^2\times[0,1]}$. **Check:** the weighted integral is $1$, the flat-cube integral decays as $L^{-4}$; this distinguishes losing one Jacobian from losing both.

16. **Control, no finite-distance edge.** Along a physical line $(x,c,d)$, compute the length in $g$ between display positions $u(R)$ and $u(M)$ for $M>R$. **Check:** it is $M-R$; despite the bounded display, reaching the face takes infinite physical length.

17. **Control, screen-flat finite-energy impostor.** Test the constant function $F=1$ as a state. **Answer:** its flat-cube squared norm is $8$, but its physical squared norm is infinite. **Check:** adding a flat-cube reflecting boundary has changed the physical Hilbert space.

18. **Control, volume cells with nonuniform coordinates.** Give vertex cell $n\in\mathbb Z^3$ the chart image of $a(n+\{t:-\tfrac12\le t<\tfrac12\}^3)$. **Check:** every cell has exactly $a^3$ physical measure, even at edges; its flat-cube volume is the product of three generally unequal chart widths.

19. **Control, operator domain.** Define $Vf(u)=\sqrt{J(u)}f(X(u))$ onto flat $L^2(du)$. **Check:** $VH V^{-1}$ with domain $V\operatorname{Dom}(H)$ preserves all spectral projections; choosing a new boundary condition at $u_i=\pm1$ is not part of this conjugation.

20. **Control, tail cutoff error.** For a nonnegative integrable density, discard points with $\max_i |u_i|>1-\varepsilon$. **Check:** deficit equals the physical energy outside $[-X(1-\varepsilon),X(1-\varepsilon)]^3$, not a universal multiple of $\varepsilon$. For translated packets the convergence is not uniform in the center.

## Exact arithmetic and reproducible numerics

21. **Control, stable arctangent deficit.** For $x>0$, compare $1-(2/\pi)\arctan(x/\ell)$ with $(2/\pi)\arctan(\ell/x)$. **Check:** real formulas are equal; with binary64 $\ell=1,x=10^{20}$, the former can round to zero while the latter is positive.

22. **Control, stable one-edge width.** For $x,h>0$, derive $u(x+h)-u(x)=(2/\pi)\arctan(\ell h/(\ell^2+x(x+h)))$. **Check:** avoid product overflow by scaled evaluation, and use $x=10^{300},h=1,\ell=1$ to distinguish loss in subtracting chart endpoints from genuine binary64 underflow of the real width.

23. **Control, integer-grid collisions.** Use symbolic integer site labels $2^{53},2^{53}+1$. **Check:** their physical separation is exactly one, but conversion of the labels to nearest binary64 already collapses them before any arctangent. Preserve labels upstream of graphics.

24. **Control, exact vertex-count transport.** Move a finite rational array by integer vectors with components $0,10^{20},10^{100}$; compute sums and nearest-neighbor differences from integer addresses. **Check:** `Fraction` outputs agree bit-for-bit; an array of chart floats used as dictionary keys need not preserve distinct vertices.

25. **Control, exact alternative chart.** Replace arctan by $r(x)=x/(1+|x|)$. **Check:** $x=r/(1-|r|)$ and $r(n+1)-r(n)=1/[(n+1)(n+2)]$ for integer $n\ge0$; use rational arithmetic as a representation-independent control. This chart is not $C^2$ at zero, so do not import smoothness claims.

26. **Open test, outward-rounded certificate.** For $n=10^6,10^{30},10^{100}$, implement interval enclosures of the exact arctangent-chart widths from 22 at increasing precision. **Pass:** each enclosure has strictly positive lower endpoint and relative width $<10^{-12}$, independently cross-checked by interval evaluation of the reciprocal-deficit difference.

27. **Open test, precision budget.** Find a sufficient bit precision for distinguishing $u(n)$ from $u(n+1)$ in a chart storing the coordinate near $1$, and separately in a chart storing the deficit. **Pass:** prove leading budgets $2\log_2 n+O(1)$ versus $\log_2 n+O(1)$ for reliably resolving adjacent values, allowing tie/algorithm details in the $O(1)$; identify absolute accuracy versus relative accuracy.

28. **Control, sum-order drift.** Sum nonnegative energies $[1,2^{-53},2^{-53}]$ from left to right and in the opposite order using round-to-nearest ties-to-even binary64. **Answer:** $1$ versus $1+2^{-52}$ for ordinary sequential sums. **Check:** exact rational total is $1+2^{-52}$, so even energy invariance under reordering needs summation discipline.

29. **Open test, interval oracle for implementation.** Give a renderer two translated packets whose rational discrete energy agrees. **Pass:** reported energy is computed from exact identifiers or encloses the exact rational value after rounding, and neither zero-width display pixels nor face-coordinate saturation alter that result.

30. **Control, clipped coordinates are not boundaries.** Apply $\min(u,1-2^{-20})$ after the chart. **Check:** find two rational physical positions $n,n+1$ with the same clipped coordinate yet distinct exact nearest-neighbor identities. E.g. $n=2^{30}$ works at $\ell=1$.

## Translation, topology, and limits of state conservation

31. **Control, exact lattice translation.** For a finite-support array $f$ and integer $v$, prove equality of $\sum |f|^2$ and $\sum_{x,i}|f(x+e_i)-f(x)|^2$ before and after $f(x)\mapsto f(x-v)$. **Check:** translate summation indices; no periodic wrapping or extra boundary edges.

32. **Control, moving versus dilating.** In three dimensions set $f_L(x)=L^{-3/2}f(x/L)$. **Check:** norm stays fixed and gradient energy is $L^{-2}$ times the original; translating the dilated state to a face does not change that, but dilation alone does. A vanishing energy sequence here is not a chart effect.

33. **Control, time-dependent translates.** Let $f_t(x)=f(x-vt)$. **Check:** a translation-invariant spatial energy is constant, but fixed-center time evolution need not be satisfied: $\partial_t f_t=-v\cdot\nabla f_t$. For a prescribed time-evolution equation substitute the derivative instead of assuming transport solves it.

34. **Control, rotations versus lattice symmetries.** Show that signed coordinate permutations preserve the infinite cubic nearest-neighbor form, but an arbitrary Euclidean rotation need not map lattice sites to lattice sites. **Falsifier:** rotate $e_1$ by $45^\circ$ in the $1,2$-plane.

35. **Control, failure with a potential.** Take one orthonormal lattice delta and Hamiltonian form equal to the nearest-neighbor form plus $V(x)=x_1^2$. **Check:** translating the delta by $(N,N,0)$ adds $N^2$ to its potential energy, despite unchanged free energy and a definite displayed edge limit.

36. **Control, weak versus strong state limit.** In $\ell^2(\mathbb{Z}^3)$, compare $\delta_{(n,n,0)}$ to the zero vector. **Check:** convergence is weak, not strong; free nearest-neighbor energy is exactly $6$ in unit-spacing forward-edge convention, although the weak limit has energy $0$.

37. **Control, compactified energy measure.** Push forward the unit box densities from 14 and 15 to finite measures on the *closed* display cube. **Check:** in the first coordinate or first two coordinates they converge weakly to point mass at $1$ or $(1,1)$, respectively, with unchanged transverse marginals. This is not a strong physical state limit or finite-distance boundary source.

38. **Control, radius-and-direction alternative.** Map $x\mapsto x/(1+\|x\|)$ into the open unit ball and compare the two rays from 04. **Check:** their radial boundary limits differ; that chart preserves asymptotic directions lost by the componentwise cube, but preserves physical energy only after the correct pullback.

39. **Open test, faithful cloud renderer.** Offer a switch that draws either the componentwise cube or the radial ball from the same set of exact physical addresses and states. **Pass:** test 04 distinguishes direction encoding while all corresponding energy values agree in both modes for each tested packet; no physical boundary is introduced.

40. **Open test, chart versus mechanism.** For a translation-invariant model compare two sequences sharing the displayed edge: fixed-shape translates and broadening packets transported to that edge. **Pass:** report center, size, norm, and physical quadratic form separately; the fixed-shape sequence keeps energy exactly, while the free massless gradient form of the broadening sequence tends to zero. Any conclusion must explicitly name the physical Hamiltonian and its vacuum/orthogonality scope; no Yang–Mills gap follows from these controls.
