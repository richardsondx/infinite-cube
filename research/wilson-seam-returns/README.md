# Three Wilson returns and the spatial seam

**Scope:** an exact finite-regulator spectral criterion and a perturbative calculation at disconnected spatial blocks. No uniform bound at equal coupling, continuum construction, or Clay verdict is claimed.

## Three successive return lengths

On a finite spatial lattice, let T be the positive gauge-projected Wilson transfer over one chosen physical lag. For a connected gauge group, let U be a nonempty open gauge-invariant set of configurations on one time slice and put Z_n = Tr(1_U T^n). This is the Wilson return partition function with the endpoint in U; do not restrict the intermediate histories. Let λ0 denote the vacuum eigenvalue and λ1 the largest excited eigenvalue. Then
\[
\lim_{n\to\infty}\left[\frac{Z_n Z_{n+2}-Z_{n+1}^2}{Z_n^2}\right]^{1/n}=\lambda_1/\lambda_0.
\]
Take powers for which the traces exist. The trace weights are \(w_i=\int_U|\psi_i|^2\). The finite Wilson kernel is real analytic on the connected product of link groups (including under compact gauge integration), so any eigenfunction with nonzero eigenvalue is analytic by its integral equation and cannot vanish on the open mark. The numerator is \(\sum_{i<j} w_i w_j(\lambda_i\lambda_j)^n(\lambda_i-\lambda_j)^2\). All terms are nonnegative; the vacuum–first-excitation terms give the asserted rate. This requires the rate in the sequence of three-length tests as \(n\to\infty\), not three finite numbers. See [the exact control](return_control.py): two positive spectral measures match returns 0–8 exactly but have excited ratios 9/32 and 31/32. It is not Wilson data. Run `python3 return_control.py`.

## Releasing one planar seam

The two blocks keep their full internal Wilson action. Temporal plaquettes, including those on connector links, are retained. Restore the crossing **spatial** plaquettes by a multiplier \(s\in[0,1]\). Let \(N\) count microscopic time slices in the return, \(u(g)=\operatorname{ReTr}(g)/2\) in SU(2), and \(B_e=\beta\sum_{t=0}^{N-1}u(U_{e,t})\) for seam bond \(e=\{v,w\}\) in the transverse lattice. Here \(U_{e,t}\) is the seam plaquette holonomy using the two connector links at \(v,w\). Take a mark that depends only on internal fields and use a nondegenerate simple interface graph (no parallel bonds). Set
\[
F_n(s)=\log Z_n(s)+\log Z_{n+2}(s)-2\log Z_{n+1}(s).
\]
Use \(N=mn\) when each transfer lag comprises \(m\) microscopic steps.

Flip the center sign of each connector link at **all** times. The reference law at zero seam and the mark are invariant; \(B_e\) acquires the product of the signs at its endpoints. Averaging the tilt exactly over these signs gives
\[
\prod_e\cosh(sB_e)\sum_{\Gamma\ {\rm even}}\prod_{e\in\Gamma}\tanh(sB_e),
\]
where even means each vertex degree is even in \(\Gamma\). Consequently \((\log Z_n)'(0)=0\), and \((\log Z_n)''(0)=\sum_e\mathbf E_{n,U,0} B_e^2\). Distinct spatial bonds drop out, but unequal times on the **same** bond do not. A static independent-Haar second-order cancellation is invalid for the periodic return.

For the untwisted open reference in temporal gauge the connector processes are independent central random walks with stationary Haar start. With \(r=I_2(\beta)/I_1(\beta)\), integrating the two connector paths at times \(t,t+d\) gives exactly \(r^{2d} u(L_{t,t+d})u(R_{t,t+d})/4\). Here L and R are the two temporal strips made from retained links on the two halves. This follows by propagating the fundamental matrix coefficient by \(r^d\) on each connector and using SU(2) Haar orthogonality at time \(t\). Their traces are gauge invariant when the two temporal sides are restored in the formula.

For periodic traces the connector walks have temporal twists inherited from the two ends. On an arc of length \(d\le N/2\), the omitted arc has normalized central density \(k^{*(N-d)}\); its normalized twist denominator is within \(\delta(N)=\lVert k^{*N}-1\rVert_\infty\) of 1. Thus the open short-arc formula has a uniform additive \(O(\delta(N-d))\) error when \(\delta(N-d)\le1/2\); rotate the unmarked arc through time or keep the mark on retained fields. This controls the connector twist, not the dependence of the retained marked half-law on the return length.

As a check with stationary, period-independent strip coefficients \(C_d\), the variance of an open window is \(S_N=N C_0+2\sum_{d=1}^{N-1}(N-d)C_d\). The unit-step second difference is \(2C_{N+1}\). In this control, extensive raw variance can cancel from the return curvature. This is not an assertion of period independence in the actual marked Wilson ensemble. At full release the even-subgraph formula retains loops and long-time correlated \(B_e\); \(|B_e|\) can grow with \(N\), so truncating that expansion is not a uniform proof.

**Next required estimate:** bound the signed, integrated seam response \(\int_0^1 F'_n(s)\,ds\) on the tuned Wilson trajectory, not the sum of its absolute microscopic contributions. An exponentially decaying upper bound with one common rate at fixed physical lag would give a Wilson floor if the disconnected baseline has the same type of bound. Neither that continuation nor the limit requirements are established here.

## A separate conditional continuum route

For a reconstructed continuum phase with positive-time source F, spectral variable \(x=e^{-hE}\) and base lag \(r_0>0\), adjacent separated correlations differ by the positive moment \(\int x^n x^{r_0/h}(1-x)\,d\mu_F(x)\). In a mixture of such phases it removes all contributions at zero energy without first selecting a phase. If a countable total family of local words has a common rate \(q^n\) on the **matched continuum moments**, every tested weighted measure vanishes on \((q,1)\). If the phase space has a full-support mixing measure and its separated word values vary continuously, the weighted measures are weakly continuous (their moments are continuous on a compact interval); lower semicontinuity on the open forbidden band upgrades the conclusion from almost every phase to every phase. A positive projection annihilating each generator annihilates its dense span. This is conditional on the candidacy and matching of the continuum construction and on the exponential bound. It is not derived from the finite return test without a bridge to that same continuum law.

References: [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf); [Wilson reflection positivity and transfer](https://doi.org/10.1016/0003-4916(78)90039-8); [candidate phase reconstruction, §6](https://mgubi.org/yang-mills-informalization/manuscript/main.html).
