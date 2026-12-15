# Scalar Gaussian observation

This numerical instrument takes a supplied discrete prior, observes one scalar signal in continuous Brownian noise and compares ordinary and square-reweighted upper-barrier crossings. It measures how much posterior variance remains on surviving paths. Observation time is an information parameter, independent of physical time.

```sh
python3 -c 'import numpy as np; np.savez("example.npz",signal=[0.,6.],features=[[0.],[1.]],weights=[999,1])'
python3 infinite_cube.py gaussian-observation example.npz --time 1 --barrier 3 --order 160
python3 -m unittest test_gaussian_observation
```

Supply a real signal of shape (n,), real features (n,d), and optional strictly positive weights (n,). Without weights each row has probability 1/n. The program centers features and refuses singular or ill-conditioned spans. Use independent data for validation when choosing signals, scales or features from observations. A sampled prior introduces uncertainty beyond quadrature errors.

For hidden row i with signal x, observe Y_s=s x+B_s. Bad paths reach a positive barrier b by T. Their conditional probability is Φ((Tx−b)/√T)+exp(2bx)Φ((−Tx−b)/√T) by reflection with drift. The leading eigenvalue of the crossing-weighted second moment in whitened coordinates is the largest bad probability under a density proportional to f² over centered linear combinations f. The example puts nearly all square weight on a rare signal.

At endpoint y=Y_T/√T the conditional survival probability is 1−exp(−2a(a−y)) for y<a=b/√T and zero above. This Brownian bridge factor does not depend on x. The posterior row weights are proportional to prior weight times exp(−(y−√T x)²/2). Integrate posterior covariance against the surviving endpoint density. The smallest eigenvalue is min_retained, the minimum of E[1_survival Var(f|Y)]/Var(f). This differs from conditional variance divided by survival probability. Both coefficient lists refer to centered input features, scaled to largest coordinate one.

Gauss–Legendre integration truncates the Gaussian mixture at ten standard deviations beyond the extreme component means. Mass error and the change from half order are diagnostics, not rigorous enclosures. Increase --order for a wider signal spread. Runtime is roughly proportional to rows times features times quadrature order plus covariance and eigensolver costs. The method only treats a scalar signal with constant drift and one fixed upper barrier. It does not estimate a posterior spectral gap.
