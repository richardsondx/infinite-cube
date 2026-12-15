# Exterior memory of a Wilson plane

Run `python3 infinite_cube.py exterior-memory --side 8 --width 2 --beta 1 --chains 8 --count 64`. Requires NumPy and C++17. Run `python3 -m unittest test_exterior_memory` for controls.

The periodic isotropic SU(2) sampler divides the time axis into equal slabs of width w by link tail. Each target is the 01 plaquette action (one minus the half trace) summed over a plane and divided by the square root of its site count. The plane starts at offset floor((w−1)/2). At w=1 it uses a far tangential link in the frozen exterior. At w≥2 it lies inside the slab. The action omits the overall coupling to permit a Haar control at zero.

Each parent is separated by two full sweeps after burn-in. Chains alternate cold/hot starts with successive seeds. For each slab restore the same parent for each of two independent conditional streams, holding all exterior links fixed. Record scores after 1, 2 and 4 interior heat-bath sweeps. No update in one slab propagates to the next slab's experiment. Vary width to change the distance to the exterior.

The first half of chains calibrates mean and scale and fits a linear predictor from exterior plane scores. At width one use planes one and two steps forward to avoid overlap. Otherwise use the target planes of neighboring slabs (one unique predictor when only two slabs). The second half evaluates the following.

* linear_score is 1−Var(target−prediction)/Var(target), a lower comparison in population for the fraction of variance explained by the entire exterior.
* depth_scores are 1−E[(A−B)²]/(2 Var(target)) for endpoints A,B. At equilibrium this equals Var(E[A|parent])/Var(target). By conditional stationarity it dominates the fraction explained by the exterior. It can also include dependence on the initial interior. At zero coupling the population score vanishes after one scan.
* partner_hit is twice the count of simultaneous endpoint exceedances divided by the total endpoint hits. At stationarity it estimates E[p(parent)²]/E[p(parent)], where p is the conditional chance of exceeding the threshold after the chosen number of sweeps. Missing hits give null. A nonzero value can arise from independent hits alone.

Delete-one-validation-chain errors condition on training. Rows in a chain are dependent. Finite estimates may be negative or nonmonotone. No equilibrium, rare-event coverage or mixing certificate is provided. Neither the sweep count nor the wall thickness denotes a physical transfer gap.
