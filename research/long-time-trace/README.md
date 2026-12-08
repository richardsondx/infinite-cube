# Long-time selected-trace: radial equivalence and time-filtered falsifier

The single selected stress-trace packet in the [short-time result](../selected-trace-packet/README.md) has unit-mass nonnegative smearing at positive times. At separation $s\ge0$ every reflected radial separation lies between $s+2\epsilon$ and $s+5\epsilon/2$. On the same selected scalar trace, the radial kernel $K(r)$ is nonnegative and nonincreasing by its positive spectral representation. Hence
$$
K(s+5\epsilon/2)\le C(s)\le K(s+2\epsilon).
$$
An exponential upper bound on either $K$ or $C$ at sufficiently large distance gives one with the same exponent on the other. Thus the long-distance proof target is one radial centered trace kernel, not a search over packet shapes or separate lag estimates. This says nothing about the full physical spectrum or the other groups.

## Checker

Let $x=e^{-2\tau E}$ and $m_j=C(2j\tau)$ on the same selected witness. The script first multiplies the spectral measure by $(1-x)^2$ to remove **all** zero-energy weight, even if a vacuum label leaked into the input. Set $z_j=m_j-2m_{j+1}+m_{j+2}$. On time-polynomial combinations up to degree $d$, use $G_{ij}=z_{i+j}$ and $D_{ij}=z_{i+j}-z_{i+j+1}$. At transfer threshold $q$, a strictly negative direction of $D-(1-q)G$ proves positive spectral weight in $x\in(q,1)$, corresponding to $0<E<-\log(q)/(2\tau)$. The code validates witnesses by combining coefficients of the same raw moment **before** choosing enclosure endpoints.

```sh
python research/long-time-trace/hankel_check.py --control
python research/long-time-trace/hankel_check.py --manifest exact-moments.json --q 9/10 --degree 1
```

Supply kind `externally-enclosed-same-witness-moments` and `intervals` for raw moments $m_0$ through $m_{2d+3}$. A user can supply an optional exact polynomial in `trial` (ascending coefficient order). In the exact atomic control all three consecutive ratios pass, but a degree-one polynomial in time finds the hidden positive-energy band using the same moments. The control includes a vacuum atom and removes it. A finite pass is **not** a certificate for all degrees or long-time decay; a below-threshold result needs actual selected continuum moment intervals. A disproof of the gap on that witness would require verified bands at thresholds going to zero.
