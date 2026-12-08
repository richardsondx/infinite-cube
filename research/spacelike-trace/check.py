#!/usr/bin/env python3
"""Contact-cancelling rational spectral-band check for selected spacelike trace."""
import argparse
from fractions import Fraction as F
import json
from math import prod
from pathlib import Path


def rat(v):
    if type(v) is int or isinstance(v, (str, F)):
        return F(v)
    raise ValueError("input requires exact rationals")


def poly(c, x):
    ans = F(0)
    for v in reversed(c):
        ans = ans*x+v
    return ans


def certificate(data):
    if not isinstance(data,dict) or data.get("kind")!="externally-enclosed-selected-spacelike-trace":
        raise ValueError("expected externally-enclosed-selected-spacelike-trace")
    rows = data.get("nodes")
    ann = data.get("annulus")
    if rows is not None:
        if not isinstance(rows,list) or any(not isinstance(r,list) or len(r)!=3 for r in rows):
            raise ValueError("provide [positive z, lower, upper] for each node")
        bounds = [tuple(map(rat,r)) for r in rows]
        z = [r[0] for r in bounds]
        if any(a>b for _,a,b in bounds):
            raise ValueError("node intervals must be ordered")
    else:
        values = data.get("momenta_squared")
        if not isinstance(values,list) or not isinstance(ann,dict):
            raise ValueError("provide nodes or momenta_squared and annulus")
        z = list(map(rat,values))
    if not 2 <= len(z) <= 64 or len(set(z))!=len(z) or min(z)<=0:
        raise ValueError("provide 2..64 positive distinct spacelike nodes")
    p0 = data.get("polynomial")
    if not isinstance(p0,list) or not p0 or len(p0)>25:
        raise ValueError("provide a nonzero polynomial in ascending order")
    P=list(map(rat,p0))
    while P and not P[-1]:
        P.pop()
    if not P:
        raise ValueError("polynomial is zero")
    M2=rat(data.get("mass_threshold_squared"))
    d=data.get("subtraction_order",3)
    if M2<=0 or type(d) is not int or not 3<=d<=32:
        raise ValueError("require positive squared threshold and 3..32 subtractions")
    degree=3+2*(len(P)-1)
    if len(z)-degree < d+1:
        raise ValueError("too few nodes for ultraviolet convergence/contact cancellation")
    w=[x*x*(-x-M2)*poly(P,-x)**2/prod(y-x for y in z if y!=x) for x in z]
    assert any(w)
    assert all(sum(c*x**j for c,x in zip(w,z))==0 for j in range(d))
    scale=sum(map(abs,w))
    w=[c/scale for c in w]
    tail_reserves = None
    if rows is not None:
        lo=sum(min(c*a,c*b) for c,(_,a,b) in zip(w,bounds))
        hi=sum(max(c*a,c*b) for c,(_,a,b) in zip(w,bounds))
    else:
        interval=ann.get("interval")
        if not isinstance(interval,list) or len(interval)!=2:
            raise ValueError("annulus.interval must enclose the normalized annulus contrast")
        lo,hi=map(rat,interval)
        r0,R,A,B=[rat(ann.get(key)) for key in ("core_radius","tail_radius","uv_upper_A","ir_upper_B")]
        if not (0 < r0 <= 1 <= R and r0 < R and A >= 0 and B >= 0 and lo <= hi):
            raise ValueError("invalid annulus/radii/envelope")
        # K(r)<=A*r^-8 on (0,r0], K(r)<=B*r^-6 on [R,infty).
        # Normalized weights, spherical cosine average, area S3 < 20.
        uv=10*A*r0*r0*sum(abs(c)*x**3 for c,x in zip(w,z))/720
        ir=10*B/(R*R)
        lo,hi=lo-uv-ir,hi+uv+ir
        tail_reserves={"core":str(uv),"tail":str(ir)}
    out={"status":"inconclusive","mass_threshold_squared":str(M2),
         "contrast_interval":[str(lo),str(hi)],"weights":[str(c) for c in w],
         "subtraction_order":d,"provenance":data.get("provenance"),"tail_reserves":tail_reserves,
         "scope":"conditional on matched selected Stieltjes law and rigorous input intervals; no full gap claim"}
    if hi<0:
        cap=M2**3*sum(abs(c)*M2**j for j,c in enumerate(P))**2 / (prod(z)*scale)
        out.update(status="certified_positive_mass_below_threshold",
                   band_trace_mass_lower=str(-hi/cap))
    return out


def control():
    def case(soft, contact):
        S=[(F(4),F(1)),(F(0),F(7))]
        if soft:
            S.append((F(1,4),F(1,100)))
        def node(z):
            y=sum(w/(s+z) for s,w in S)+poly(contact,z)
            return [z,y,y]
        return certificate(dict(kind="externally-enclosed-selected-spacelike-trace",
            mass_threshold_squared=1, polynomial=[-4,1], nodes=[node(z) for z in range(1,10)],
            provenance="exact positive spectral atoms with an arbitrary contact polynomial; not Wilson"))
    yes=case(True,[19,-700,1200])
    assert yes["status"]=="certified_positive_mass_below_threshold"
    assert yes["contrast_interval"]==case(True,[0])["contrast_interval"]
    no=case(False,[-123,94,1300])
    assert no["contrast_interval"]==["0","0"] and no["status"]=="inconclusive"
    # Rehearse the signed annulus arithmetic separately: these supplied
    # bounds are a synthetic input, not independently enclosed Wilson data.
    ann=certificate({"kind":"externally-enclosed-selected-spacelike-trace",
        "mass_threshold_squared":1,"polynomial":[-4,1],"momenta_squared":list(range(1,10)),
        "annulus":{"interval":["-1/1000","-1/1000"],"core_radius":"1/10000",
                   "tail_radius":"1000","uv_upper_A":1,"ir_upper_B":1},
        "provenance":"synthetic enclosure arithmetic test; not a field measurement"})
    assert ann["status"]=="certified_positive_mass_below_threshold" and ann["tail_reserves"] is not None
    return {"soft_case":yes,"no_soft_control":no,"annulus_arithmetic_control":ann}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--control",action="store_true")
    group.add_argument("--manifest",type=Path)
    args=parser.parse_args()
    try:
        print(json.dumps(control() if args.control else certificate(json.loads(args.manifest.read_text())),indent=2))
    except (OSError, ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))
