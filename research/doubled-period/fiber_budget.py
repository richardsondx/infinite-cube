"""Exact margin arithmetic for the full midpoint Hellinger criterion.

This verifies bounds supplied by a separate same-law certificate. It does
not sample a Wilson lattice or prove that supplied input bounds are valid.
"""
from fractions import Fraction as F

def sqrt_ceiling(x, scale=10**12):
    from math import isqrt
    x = F(x)
    if x < 0:
        raise ValueError("square root of negative budget")
    n = isqrt((x.numerator * scale**2) // x.denominator)
    if F(n * n, scale**2) < x:
        n += 1
    return F(n, scale)

def gate(coarse, closure, fibers, q, endpoint_tv=0):
    """Test r<q using certified upper bounds on mean Hellinger losses."""
    coarse, closure, q, endpoint_tv = map(F, (coarse, closure, q, endpoint_tv))
    fibers = tuple(map(F, fibers))
    if any(not 0 <= x <= 1 for x in (coarse, closure, endpoint_tv, *fibers)):
        raise ValueError("each bound must lie in [0,1]")
    if not 0 < q < 1:
        raise ValueError("ratio threshold must lie in (0,1)")
    # TV of two product draws is at most 1 - (1-TV)^2 by a product coupling.
    d_emulator = min(F(1), coarse + 2 * endpoint_tv - endpoint_tv**2)
    d = min(F(1), (sqrt_ceiling(d_emulator) + sqrt_ceiling(2 * closure))**2 + sum(fibers))
    p = (1 - d)**2
    return {"mean_deficit_upper": d, "purity_lower": p,
            "certifies": p > (1 + q*q)/(1 + q)**2}

def check():
    r = F(1,2)
    assert gate(F(1,9),0,[],r)["purity_lower"] > F(5,9)
    assert gate(0,0,[],r)["certifies"]  # Unsafe if fine information is simply omitted.
    # Positive half-cylinder kernel [[1,s],[s,1]]. Forgetting its bit gives
    # a deterministic coarse midpoint, although fine states remember it.
    s = F(1,100)
    b = 2*s/(1+s*s)
    d = (1-b)/2
    assert not gate(0,0,[d],r)["certifies"]
    assert (1+b*b)/2 < F(5,9)  # Full purity itself also fails in this example.
    assert not gate(0,0,[F(1,40)]*12,r)["certifies"]
    assert not gate(0,F(1,5),[],r)["certifies"]
    assert not gate(0,0,[],r,endpoint_tv=F(1,6))["certifies"]
    assert gate(F(1,100),F(1,200),[F(1,50),F(1,40)],r)["certifies"]
    try:
        gate(0,0,[-F(1,5)],r)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted negative error budget")
    print("Exact midpoint-fiber controls passed; no tuned Wilson inputs certified.")

if __name__ == "__main__":
    check()
