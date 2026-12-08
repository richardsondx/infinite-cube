"""Audit an exact SU(2) conditional small-cap bound and rare-state controls."""
from fractions import Fraction as F
import argparse
import json
import math

def cluster(size,delta=F(1,2**38)):
    if not isinstance(size,int) or not 1<=size<=100000:
        raise ValueError("size must be in [1,100000]")
    delta=F(delta)
    if not 0<delta<=1:
        raise ValueError("delta must be in (0,1]")
    p=min(F(1),5*delta**3)
    roots=(size+12)//13
    eta=min(F(1),144**(size-1)*p**roots)
    return {"size_at_fixed_root":size,"delta":str(delta),"uniform_single_cap_bound":str(p),
            "private_link_count_lower":roots,"cluster_bound_float":float(eta),
            "cluster_bound_log10":math.log10(eta.numerator)-math.log10(eta.denominator),
            "exact_cluster_at_most_2_to_minus_m":eta<=F(1,2**size),
            "uniform_2_to_minus_m_for_all_positive_sizes":144**13*p<=F(1,2**13),
            "scope":"one anchored connected cluster marked by a narrow invariant SU(2) center cap; not a generic bad block"}

def rare_model(p=F(1,10**8), h=F(1,10**6)):
    a,b=F(p),F(h)
    if not (0<a<1 and 0<b<1):
        raise ValueError("stationary mass and spectral defect must lie in (0,1)")
    P=[[1-a*b,a*b],[(1-a)*b,1-(1-a)*b]]
    v=[-a,1-a]
    assert [sum(x*y for x,y in zip(row,v)) for row in P]==[(1-b)*x for x in v]
    assert (1-a)*P[0][1]==a*P[1][0]
    return {"bad_stationary_mass":str(a),"bad_region_mass_of_slow_state":str(1-a),"slow_eigenvalue":str(1-b),
            "scope":"exact positive reversible two-state control, not Wilson"}

def log_sinhc(x):
    if x<1e-6:return x*x/6
    if x<20:return math.log(math.sinh(x)/x)
    return x-math.log(2*x)+math.log1p(-math.exp(-2*x))

def cap_quad(h,D,alignment,delta):
    """Actual one-link tilted Haar conditional, only deterministic quadrature."""
    if not 0<=h<=D or not -1<=alignment<=1 or not 0<delta<=1:
        raise ValueError("invalid cap parameters")
    return cap_probability(h,delta/math.sqrt(1+D),alignment)

def cap_probability(h,r,alignment=1):
    from scipy.integrate import quad
    from scipy.special import ive
    if not math.isfinite(h) or not 0<=h or not 0<r<=math.pi or not -1<=alignment<=1:
        raise ValueError('invalid cap parameters')
    b=math.sqrt(max(0.,1-alignment**2))
    norm=math.pi*ive(1,h)/h if h else math.pi/2
    def f(y):
        t=r*y
        trig=math.sin(t)
        log_weight=h*((alignment-1)-2*alignment*math.sin(.5*t)**2)+log_sinhc(h*b*trig)
        return math.exp(log_weight)*(trig/r)**2
    value,_=quad(f,0,1,epsabs=1e-11,epsrel=1e-11)
    return value*r**3/norm

def run_quadrature():
    rows=[]
    for D in [0,1,6,24,120,600,3000,1e4]:
        for frac in [0,.125,.5,1]:
            for cosine in [-1,-.5,0,.8,1]:
                for δ in [.125,.25,.5,2**-38]:
                    value=cap_quad(D*frac,D,cosine,δ)
                    rows.append((D,D*frac,cosine,δ,value))
                    assert 0<=value<=min(1.,5*δ**3)
    highest=max(row[-1]/(5*row[3]**3) for row in rows)
    return {"cases":len(rows),"max_fraction_of_analytic_cap_bound":highest,
            "broad_cap_adversarial_one_link":[{"beta":beta,"radius":math.pi/3,"conditional_probability":cap_probability(6*beta,math.pi/3)} for beta in (0,1,2,4,8,12)],
            "scope":"conditional SU(2) tilted Haar law only; not an equilibrium or continuum simulation"}

def add_arguments(p):
    p.add_argument('--size',type=int,default=64)
    p.add_argument('--delta',default="1/274877906944")
    p.add_argument('--quadrature',action='store_true')

def run_from_args(a):
    out={"rooted_cluster":cluster(a.size,F(a.delta)),"negative_control":rare_model()}
    if a.quadrature:out["quadrature"]=run_quadrature()
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);add_arguments(p)
    print(json.dumps(run_from_args(p.parse_args()),indent=2))
