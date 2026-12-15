"""Finite tests of mode persistence across geometry, mesh and volume."""
from fractions import Fraction as Q
from math import ceil, isqrt, pi, sin


def width(m, n):
    """Normalized squared-mode return in the three-layer Gaussian control."""
    if any(type(x) is not int or x < 1 for x in (m, n)):
        raise ValueError("Expected two positive integer dimensions")
    lam = sum(4 * sin(pi / (2 * (x + 1))) ** 2 for x in (m, n))
    return (1 + 3 * lam + lam**2)**-2


def root(q):
    scale = 10**18
    i = isqrt(q.numerator * scale**2 // q.denominator)
    return Q(i, scale), Q(i + 1, scale)


def physical(box, steps, mass):
    """One physical time unit. Integer box length and steps per unit."""
    if any(type(t) is not int or t < 1 for t in (box, steps)) or mass not in (0, 1):
        raise ValueError("Expected positive integer sizes and mass 0 or 1")
    if steps > 1024 or not 2 <= steps * box <= 10**6:
        raise ValueError("Use 2 to 1000000 spatial intervals and at most 1024 steps")
    # Bound the Dirichlet frequency, then round the time-one return outward.
    x = Q(333, 106) / (2 * box * steps)
    y = Q(355, 113) / (2 * box * steps)
    a = 12 * (x - x**3 / 6)**2 + Q(mass**2, steps**2)
    b = 12 * y**2 + Q(mass**2, steps**2)
    lower = 1 + b / 2 - root(b + b*b / 4)[1]
    upper = 1 + a / 2 - root(a + a*a / 4)[0]
    if not 0 < lower < upper < 1:
        raise ArithmeticError("Unresolved frequency")
    # Round the single-step interval before exponentiation for large meshes.
    scale = 10**15
    lo = Q(int(lower * scale), scale)**(2 * steps)
    hi = Q(ceil(upper * scale), scale)**(2 * steps)
    return Q(int(lo * scale), scale), Q(ceil(hi * scale), scale)


def moments(box, steps, mass):
    lo, hi = physical(box, steps, mass)
    context = dict(group="scalar", hierarchy="Gaussian control", character="single",
                   tau="1", enumeration="control", source="modescope")
    return dict(context=context, cut="1/2", prefix=[dict(
        context=context, i=1, word="quadratic mode", kind="synthetic",
        C=[[str(lo**j), str(hi**j)] for j in range(6)],
        evidence=f"Dirichlet box {box}, steps {steps}, mass {mass}")])
