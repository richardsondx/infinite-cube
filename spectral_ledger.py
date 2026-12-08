"""Exact spectral edge controls, conditional on a selected physical transfer operator."""
from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction as F
from math import comb
import json
from pathlib import Path


def tail_moment(k):
    # Probability 15/16^j at x=1-2^(-j-2), j >= 1.
    return sum(F((-1)**i*comb(k,i)*15, 2**(2*i)*(2**(4+i)-1))
               for i in range(k+1))


def mpoly(p,a):
    out=[F(0)]*(len(p)+1)
    for i,v in enumerate(p):
        out[i]-=a*v
        out[i+1]+=v
    return out


def finite_twins(depth):
    if not 1<=depth<=24:
        raise ValueError("control match depth must be in [1,24]")
    points=[F(i+1,2*(depth+1)) for i in range(depth+1)]
    base=F(1,depth+1)
    correction=[]
    for i,x in enumerate(points):
        p=[F(1)]
        normal=F(1)
        for j,y in enumerate(points):
            if i!=j:
                p=mpoly(p,y)
                normal*=x-y
        correction.append(sum(v*tail_moment(k) for k,v in enumerate(p))/normal)
    # All finite weights remain positive; all new edge atoms have positive weight.
    eps=base/(1+2*max(abs(v) for v in correction))
    weights=[base-eps*v for v in correction]
    assert min(weights)>0
    def gapped(k):
        return base*sum(x**k for x in points)
    def gapless(k):
        return sum(p*x**k for p,x in zip(weights,points))+eps*tail_moment(k)
    assert all(gapped(k)==gapless(k) for k in range(depth+1))
    # The tail also has finite inverse vacuum-filter mass:
    # sum (15/16^j)/(1-x_j)^2 = 80. Finite nodes contribute <=4.
    assert sum(v/(1-x)**2 for x,v in zip(points,weights))+80*eps<100
    return {"control":"exact diagonal spectral models; not Wilson data",
            "matched_moments_inclusive":[0,depth],
            "matching_exact":True,"gapless_tail_weight_exact":str(eps),
            "gapped_transfer_edge":"1/2","gapless_transfer_edge":"1",
            "gapped_radius":"2","gapless_radius":"1",
            "first_unmatched_delta":str(gapless(depth+1)-gapped(depth+1)),
            "why":"Positive spectral weights extend arbitrarily close to 1 only in the second model."}


def bessel_interval(n,b,terms):
    from math import factorial
    first=(b/2)**n/factorial(n)
    total=term=first
    for k in range(1,terms):
        term*=b*b/(4*k*(n+k))
        total+=term
    ratio=b*b/(4*terms*(n+terms))
    if ratio>=1:
        raise ValueError("increase terms until the series remainder contracts")
    return total,total+term*ratio/(1-ratio)


def plaquette(beta,terms):
    if not 0<beta<=64 or not 1<=terms<=256:
        raise ValueError("require 0<beta<=64 and 1..256 series terms")
    a,b=bessel_interval(2,beta,terms)
    c,d=bessel_interval(1,beta,terms)
    lo,hi=(a/d)**4,(b/c)**4
    return {"control":"SU(2) Wilson zero spatial coupling; one normalized plaquette channel only",
            "beta_temporal":str(beta),"one_lattice_time_step":True,
            "transfer_eigenvalue_interval":[str(lo),str(hi)],
            "transfer_eigenvalue_interval_display":[float(lo),float(hi)],
            "not_a_clay_certificate":True}


def grade_moments(data,q):
    if not 0<q<1:
        raise ValueError("test threshold q must be in (0,1)")
    if not isinstance(data,dict) or data.get("kind")!="externally-bounded-filtered-moments":
        raise ValueError("use externally-bounded-filtered-moments; empirical reports are unsupported")
    if not isinstance(data.get("basis_description"),str) or not data["basis_description"].strip():
        raise ValueError("identify the common selected-state probe bank and its normalization")
    intervals=[]
    raw=data.get("intervals")
    if not isinstance(raw,list):
        raise ValueError("intervals must be a list of [lower, upper] pairs")
    for item in raw:
        if not isinstance(item,list) or len(item)!=2:
            raise ValueError("each interval needs [lower, upper]")
        try:
            lo,hi=(F(str(v)) for v in item)
        except (ValueError,ZeroDivisionError) as exc:
            raise ValueError("each bound must be a finite rational") from exc
        if not 0<=lo<=hi:
            raise ValueError("moment enclosures must satisfy 0 <= lower <= upper")
        intervals.append((lo,hi))
    if len(intervals)<2 or any(c[0]>p[1] for p,c in zip(intervals,intervals[1:])):
        raise ValueError("need consecutive, consistent nonincreasing moment enclosures")
    certs=[{"k":i,"signed_lower_bound":str(c[0]-q*p[1])}
           for i,(p,c) in enumerate(zip(intervals,intervals[1:])) if c[0]>q*p[1]]
    return {"threshold":str(q),"support_above_q_if_input_valid":bool(certs),
            "witnesses":certs,"can_certify_gap_from_finite_moments":False,
            "provenance":"conditional interval arithmetic only; theory and supplied errors are not verified"}


def add_arguments(parser):
    sub=parser.add_subparsers(dest="operation",required=True)
    t=sub.add_parser("twins",help="exact equal finite moments, opposite spectral edge")
    t.add_argument("--depth",type=int,default=12)
    w=sub.add_parser("plaquette",help="exact zero-spatial-coupling SU(2) channel control")
    w.add_argument("--beta-temporal",type=F,default=F(2))
    w.add_argument("--terms",type=int,default=24)
    m=sub.add_parser("grade",help="conditional witness from externally enclosed selected moments")
    m.add_argument("manifest",type=Path)
    m.add_argument("--q",type=F,required=True)


def run_from_args(a):
    if a.operation=="twins":
        return finite_twins(a.depth)
    if a.operation=="plaquette":
        return plaquette(a.beta_temporal,a.terms)
    return grade_moments(json.loads(a.manifest.read_text(),parse_float=Decimal),a.q)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        p.error(str(exc))
