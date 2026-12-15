# Exceptional paths and update energy

Run `python3 infinite_cube.py exceptional-energy samples.npz --delta 0.1`. A synthetic example for independent fair-sign redraws follows.

```python
import numpy as np
from itertools import product
x,a,b = np.array(list(product([-1.,1.],repeat=3))).T
np.savez('samples.npz', features=x[:,None], probability=(x+1)/2,
         replicas=np.stack([a,b],axis=1)[:,None,:,None], rates=[1.])
```

Expect min_K = 0.4. Run `python3 -m unittest test_exceptional_energy`.

Each equally weighted row contains real feature values (n,d), a conditional event probability (n,), and paired feature values (n,updates,2,d) from two independent conditional redraws for each update. Supply a positive rate per update. For a scalar observation one may supply the probability of hitting a barrier given the original state. The CLI assumes these sampling semantics and cannot validate them from the arrays.

Center the original features into z. G averages zzᵀ. Q averages zzᵀ times the event probability. D averages the rate-weighted sum of half the outer products of paired differences. With correct conditional sampling this last form estimates the sum of conditional variances. The largest generalized eigenvalue of (Q−δG,D), floored at zero, is the smallest nonnegative K giving Q≤δG+KD on the empirical span. Coefficients describe a maximizing direction for the signed quotient, even if the floor is active. The worst square mass separately maximizes Q/G. Refuse singular G or D instead of silently removing directions.

A population lower proxy for D makes passing sufficient and failure inconclusive. Finite sampling can err in both directions. Use separate validation data and account for dependent rows. This audit gives no confidence guarantee or bound outside the supplied span.
