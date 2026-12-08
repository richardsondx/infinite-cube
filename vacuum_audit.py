"""Conditional Wilson thermal-to-vacuum error arithmetic; not a source of purity bounds."""
from __future__ import annotations
import argparse
from decimal import Decimal
from fractions import Fraction as F
import json
from pathlib import Path


def rational(value):
    try:
        if type(value) is bool:
            raise ValueError
        return F(str(value))
    except (TypeError,ValueError,ZeroDivisionError) as exc:
        raise ValueError("need an exact finite rational") from exc


def reserve(purity_L,purity_arc,probe_sup,q):
    if not (0<purity_L<=1 and 0<purity_arc<=1 and probe_sup>=0 and 0<q<1):
        raise ValueError("purities in (0,1], norm upper >=0 and q in (0,1) required")
    eps=1-purity_L
    e0=6*eps*probe_sup**2
    et=(5*eps+1/purity_arc-1)*probe_sup**2
    return e0,et,q*e0+et


def grading(data):
    keys={"kind","description","period_steps","lag_steps","purity_lower_period",
          "purity_lower_arc","probe_sup_upper","q","periodic_reference","periodic_lagged"}
    if not isinstance(data,dict) or set(data)!=keys or data["kind"]!="externally-enclosed-periodic-wilson":
        raise ValueError("requires externally enclosed periodic covariance and actual projected purity")
    L,j=data["period_steps"],data["lag_steps"]
    if type(L) is not int or type(j) is not int or not 1<=j<L:
        raise ValueError("require positive lag shorter than period")
    if not isinstance(data["description"],str) or not data["description"].strip():
        raise ValueError("identify the probe and Hilbert space")
    pL,pa,M,q=(rational(data[k]) for k in ("purity_lower_period","purity_lower_arc","probe_sup_upper","q"))
    try:
        a,b=map(rational,data["periodic_reference"])
        c,d=map(rational,data["periodic_lagged"])
    except (TypeError,ValueError) as exc:
        raise ValueError("supply two lower/upper pairs") from exc
    if not 0<=a<=b or c>d:
        raise ValueError("inconsistent covariance intervals")
    e0,et,e=reserve(pL,pa,M,q)
    contrast=(q*a-d-e,q*b-c+e)
    ref_lower=max(F(0),a-e0)
    grade="unresolved"
    if ref_lower>0:
        if contrast[0]>0:grade="positive frozen-direction contrast"
        if contrast[1]<0:grade="negative frozen-direction contrast"
    return {"scope":"conditional selected finite-volume vacuum on supplied compatible Hilbert space; not continuum",
            "requires_independent_purity_and_covariance_enclosures":True,"period_steps":L,
            "remaining_arc_steps":L-j,"covariance_error_upper":[str(e0),str(et)],"contrast_error_upper":str(e),
            "reference_lower":str(ref_lower),"signed_vacuum_contrast_interval":list(map(str,contrast)),
            "if_all_input_bounds_valid":grade,"mass_gap_certificate":False}


def seam_log_bounds(data):
    """Conditional lower/upper purity bounds from verified seam expectations.

    Coordinates θ change from two separate periods to the joined double period;
    mean score difference d(log Z)/dθ is monotone by convexity. This checker
    does not identify the partition functions or certify ensemble estimates.
    """
    if not isinstance(data,dict) or data.get("kind")!="externally-enclosed-seam-response":
        raise ValueError("requires independently enclosed seam expectations")
    raw=data.get("nodes")
    if not isinstance(raw,list) or len(raw)<2:
        raise ValueError("need both endpoint nodes")
    nodes=[]
    for row in raw:
        if not isinstance(row,list) or len(row)!=3:
            raise ValueError("each node must be [theta, mean lower, mean upper]")
        t,lo,hi=map(rational,row)
        if lo>hi:
            raise ValueError("reversed mean bounds")
        nodes.append((t,lo,hi))
    if nodes[0][0]!=0 or nodes[-1][0]!=1:
        raise ValueError("seam nodes must cover theta=0 to theta=1")
    if any(a[0]>=b[0] or a[1]>b[2] for a,b in zip(nodes,nodes[1:])):
        raise ValueError("non-increasing grid or inconsistent monotone response")
    loglo=sum((b[0]-a[0])*a[1] for a,b in zip(nodes,nodes[1:]))
    loghi=min(F(0),sum((b[0]-a[0])*b[2] for a,b in zip(nodes,nodes[1:])))
    if loglo>loghi:
        raise ValueError("enclosures inconsistent with normalized purity at most 1")
    return {"log_purity_interval":[str(loglo),str(loghi)],
            "purity_lower_exact":str(max(F(0),1+loglo)),
            "note":"Tangent lower bound e^x >= 1+x. Conditional on correct projected seam partition functions and all external response bounds."}


def mat(a,b):
    return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]


def trace(a):
    return sum(r[i] for i,r in enumerate(a))


def finite_period_twins(periods=(2,3,5),b=2):
    """Identical all periodic words of one multiplication probe up to given periods."""
    coef=[1]
    for m in periods:
        c=[0]*(len(coef)+1)
        for j,v in enumerate(coef):
            c[j]+=v;c[j+1]-=b**m*v
        coef=c
    assert coef[0]==1
    r=F(1,2)
    def R(t):
        return [[(1+r**t)/2,(1-r**t)/2],[(1-r**t)/2,(1+r**t)/2]]
    probes=([[1,0],[0,-1]],[[1,0],[0,1]])
    def word(gaps,choice):
        x=[[F(1),0],[0,F(1)]]
        for t in gaps:
            x=mat(x,mat(R(t),probes[choice]))
        return trace(x)
    tested=0
    for m in periods:
        assert sum(v*F(1,b)**(j*m) for j,v in enumerate(coef))==0
        for gaps in ([m],[0,m],[1,m-1],[0,1,m-1]):
            u,v=word(gaps,0),word(gaps,1)
            x=sum(abs(a)*F(1,b)**(j*m)*(u if a>0 else v) for j,a in enumerate(coef))
            y=sum(abs(a)*F(1,b)**(j*m)*(v if a>0 else u) for j,a in enumerate(coef))
            assert x==y
            tested+=1
    # At j=0 the only top block has probe Z in model A and identity in B.
    # The first has zero mean, vacuum variance 1 and lag-one covariance r.
    return {"periods":list(periods),"common_transfer_dimension":2*sum(abs(a) for a in coef),
            "exact_periodic_tests":tested,"selected_vacuum_covariances_lag_1":["1/2","0"],
            "same_partition_functions":True,"models_solve_wilson":False}


def controls():
    L,j=16,3
    r=F(1,2)
    pp=lambda m:(1+r**(2*m))/(1+r**m)**2
    d={"kind":"externally-enclosed-periodic-wilson","description":"exact two-state control (not Wilson)",
       "period_steps":L,"lag_steps":j,"purity_lower_period":pp(L),
       "purity_lower_arc":pp(L-j),"probe_sup_upper":1,"q":"1/4",
       "periodic_reference":[1,1],"periodic_lagged":[(r**j+r**(L-j))/(1+r**L)]*2}
    z=grading(d)
    assert z["if_all_input_bounds_valid"]=="positive frozen-direction contrast"
    a,b=map(F,z["signed_vacuum_contrast_interval"])
    assert a < F(1,4)-r**j < b
    z["control_true_vacuum_contrast"]=str(F(1,4)-r**j)
    # This is a different trap: fixed gap but purity decays with volume.
    # The tensor products have first excitation eigenvalue r at every N.
    base=pp(2)
    assert base<1
    product=[{"independent_factors":n,"purity_display":float(base**n)}
             for n in (1,8,32,128)]
    return {"finite_period_nonidentifiability":finite_period_twins(),"purity_control":z,
            "gapped_tensor_purity_control":{"vacuum_first_excited_transfer":"1/2",
                                           "trace_at_period_steps":2,"records":product}}


def add_arguments(p):
    p.add_argument("manifest",type=Path,nargs="?",help="externally enclosed finite periodic and purity data")
    p.add_argument("--control",action="store_true")
    p.add_argument("--seam",action="store_true",help="grade externally enclosed seam-response means")


def run_from_args(args):
    if args.control:
        return controls()
    if not args.manifest:
        raise ValueError("give a manifest or --control")
    data=json.loads(args.manifest.read_text(),parse_float=Decimal)
    return seam_log_bounds(data) if args.seam else grading(data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2))
    except (OSError,ValueError) as exc:
        p.error(str(exc))
