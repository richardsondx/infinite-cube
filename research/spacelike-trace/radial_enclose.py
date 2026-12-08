#!/usr/bin/env python3
"""Enclose the signed radial trace integral from rigorous, monotone point data."""
import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from check import certificate, rat

S3 = (2*F(333,106)**2, 2*F(355,113)**2)


def coeff(z,w,n):
    return sum(c*(-p)**n for p,c in zip(z,w))/(4**n*factorial(n)*factorial(n+1))


def remainder(z,w,n,b):
    # Truncate cosine at order 2n+1 and average its absolute remainder
    # over the sphere; the odd Taylor coefficient is zero.
    return b**(2*n+2)*sum(abs(c)*p**(n+1) for p,c in zip(z,w))/(
        4**(n+1)*factorial(n+1)*factorial(n+2))


def mul(x,y):
    values = [i*j for i in x for j in y]
    return min(values),max(values)


def annulus(z,w,points,n):
    if not 2<=len(points)<=1025 or type(n) is not int or not 0<=n<=128:
        raise ValueError("require 2..1025 radius nodes and integer Taylor order 0..128")
    if any(not isinstance(x,list) or len(x)!=3 for x in points):
        raise ValueError("radius entries are [r, lower, upper]")
    x=[tuple(map(rat,p)) for p in points]
    if x[0][0]<=0 or any(a[0]>=b[0] for a,b in zip(x,x[1:])):
        raise ValueError("positive radii must strictly increase")
    if any(lo<0 or lo>hi for r,lo,hi in x):
        raise ValueError("kernel intervals must be ordered and nonnegative")
    upper=[]
    for _,_,u in x:
        upper.append(min(u,upper[-1]) if upper else u)
    lower=[]
    for _,l,_ in reversed(x):
        lower.append(max(l,lower[-1]) if lower else l)
    lower.reverse()
    if any(lo>hi for lo,hi in zip(lower,upper)):
        raise ValueError("point enclosures incompatible with monotonicity")

    c=[coeff(z,w,j) for j in range(n+1)]
    slope=sum(abs(wi)*(1+zi)/2 for zi,wi in zip(z,w))
    cubic=sum(abs(wi)*zi**3 for zi,wi in zip(z,w))/factorial(6)
    total_lo=F(0)
    total_hi=F(0)
    rows=[]
    for i in range(len(x)-1):
        a,b=x[i][0],x[i+1][0]
        center=(a+b)/2
        r3=(b**4-a**4)/4
        err=remainder(z,w,n,b)
        p=sum(cj*(b**(2*j+4)-a**(2*j+4))/(2*j+4) for j,cj in enumerate(c))
        # Bound the true derivative via sine's Taylor remainder, keeping
        # the same cancellations as in the original signed stencil.
        local_slope=sum(2*j*abs(cj)*b**(2*j-1) for j,cj in enumerate(c) if j)+(2*n+2)*err/b
        err=min(err,1+abs(p)/r3)
        wcenter=sum(cj*center**(2*j) for j,cj in enumerate(c))
        wabs=min(F(1),cubic*b**6,abs(wcenter)+remainder(z,w,n,center)+min(slope,local_slope)*(b-a)/2)
        A,B=lower[i+1],upper[i]
        mean=(A+B)/2
        prop=(B-A)/2*wabs*r3
        mid=mean*p
        slack=mean*err*r3+prop
        lo,hi=mul((mid-slack,mid+slack),S3)
        total_lo+=lo
        total_hi+=hi
        rows.append((hi-lo,a,b,prop,mean*err*r3))
    return (total_lo,total_hi),sorted(rows,reverse=True)


def grade(data):
    if not isinstance(data,dict) or data.get("kind")!="externally-enclosed-selected-radial-shells":
        raise ValueError("expected externally-enclosed-selected-radial-shells")
    z=list(map(rat,data["momenta_squared"]))
    g={"kind":"externally-enclosed-selected-spacelike-trace",
       **{k:data[k] for k in ("mass_threshold_squared","polynomial")},
       "subtraction_order":data.get("subtraction_order",3)}
    exact_weights=certificate(dict(g,nodes=[[p,0,0] for p in z]))["weights"]
    w=list(map(rat,exact_weights))
    points=data.get("points")
    if not isinstance(points,list):
        raise ValueError("expected point enclosures")
    interval,worst=annulus(z,w,points,data.get("terms",24))
    itr={"interval":interval,"core_radius":points[0][0],"tail_radius":points[-1][0],
         "uv_upper_A":data.get("uv_upper_A"),"ir_upper_B":data.get("ir_upper_B")}
    verdict=certificate(dict(g,momenta_squared=z,annulus=itr,provenance=data.get("provenance")))
    verdict.update(annulus_enclosure=[str(v) for v in interval],
                   largest_uncertainty_shells=[{"radii":[str(a),str(b)],"width":str(width),
                      "radial_variation_before_sphere_area":str(prop),
                      "kernel_remainder_before_sphere_area":str(rem)}
                      for width,a,b,prop,rem in worst[:5]])
    return verdict


def control():
    z=list(map(F,range(1,8)))
    g={"kind":"externally-enclosed-selected-spacelike-trace","mass_threshold_squared":1,
       "polynomial":[1],"nodes":[[p,0,0] for p in z]}
    w=list(map(F,certificate(g)["weights"]))
    # Monotone non-Wilson fixture K(r)=1/r^2 on [1/2,1].
    # Independently integrate r W(r) using its Taylor series with remainder.
    a,b=F(1,2),F(1)
    n=36
    p=sum(coeff(z,w,j)*(b**(2*j+2)-a**(2*j+2))/(2*j+2) for j in range(n+1))
    slack=remainder(z,w,n,b)*(b*b-a*a)/2
    target=mul((p-slack,p+slack),S3)
    def go(k):
        radii=[a+(b-a)*F(j,k) for j in range(k+1)]
        return annulus(z,w,[[r,1/r**2,1/r**2] for r in radii],16)[0]
    coarse,fine=go(4),go(128)
    assert coarse[0] <= target[0] <= target[1] <= coarse[1]
    assert fine[0] <= target[0] <= target[1] <= fine[1]
    assert fine[1]-fine[0]<coarse[1]-coarse[0]
    return {"fixture":"known monotone radial function, no Wilson claim",
            "coarse_width":float(coarse[1]-coarse[0]),
            "fine_width":float(fine[1]-fine[0]),"reference":[float(y) for y in target]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    a=p.add_mutually_exclusive_group(required=True)
    a.add_argument("--control",action="store_true")
    a.add_argument("--manifest",type=Path)
    args=p.parse_args()
    try:
        print(json.dumps(control() if args.control else grade(json.loads(args.manifest.read_text())),indent=2))
    except (ValueError,KeyError,OSError,ZeroDivisionError) as e:
        p.error(str(e))
