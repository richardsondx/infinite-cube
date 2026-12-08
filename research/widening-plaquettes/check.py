"""Quadrature/stable controls of the proof ingredients; does not sample Wilson vacua."""
import math
from itertools import product
from scipy.integrate import quad
from scipy.special import ive
def moments(h):
    A=1+h
    f=lambda z:math.sqrt(max(0,z*(2-z/A)))*math.exp(-z*h/A)
    hi=min(2*A,150.)
    Z=quad(f,0,hi,epsabs=1e-11)[0]
    e1=quad(lambda z:z*f(z),0,hi,epsabs=1e-11)[0]/Z
    e2=quad(lambda z:z*z*f(z),0,hi,epsabs=1e-11)[0]/Z
    return ((e2-e1**2), (2*e1-e2/A)/3)
for h in [0,.01,.1,1,2,4,16,100,1000,100000,1000000]:
    scaled_rad,scaled_tan=moments(h)
    assert scaled_rad>=2**-22 and scaled_tan>=2**-13
print("11 radial/tangential quadrature controls; scaled values at h=10^6:", moments(1000000))
for L in [4,6,8,12,16]:
    # (1,2) and (1,3) oriented plaquettes hit one retained direction-1 link.
    # (2,3) orientation hits none. Computationally verify the two noncoincident
    # opposite direction-1 links on each retained link.
    keep=lambda x:(x[1]+x[2])%2==0
    for x in product(range(L),repeat=3):
        for i in [1,2]:
            a=list(x); a[i]=(a[i]+1)%L
            d=list(x); d[i]=(d[i]-1)%L
            assert keep(x)!=keep(a) and keep(x)!=keep(d)
            assert a!=d
print("5 even tori: independent link blocks and exact coefficient cover.")
for bt in [0,.1,1,2.5,8,40,256,2048]:
    r=ive(2,bt)/ive(1,bt) if bt else 0.
    assert 1-r**8 > 2**-34/(1+2*bt)**3
print("8 exact electric regime formula evaluations: defect exceeds proved coefficient.")
