#!/usr/bin/env python3
"""Certify common-phase feasibility from joint central moment enclosures."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import comb, prod
from pathlib import Path


def q(x):
    if type(x) is not int and not isinstance(x,str):
        raise ValueError("rational inputs must be integers or strings")
    return F(x)


def threshold_polynomial(n,k):
    # Ascending coefficients of Pr[Binomial(n,x)>=k].
    p=[0]*(n+1)
    for j in range(k,n+1):
        for r in range(n-j+1):
            p[j+r]+= comb(n,j)*comb(n-j,r)*(-1)**r
    return p


def evaluate(p,x):
    a=F(0)
    for c in reversed(p):
        a=a*x+c
    return a


def prepare(criteria):
    if not isinstance(criteria,list) or not 1<=len(criteria)<=8:
        raise ValueError("provide 1..8 criteria")
    polys,eps=[],[]
    for one in criteria:
        n,k=one["degree"],one["cut"]
        b=q(one["threshold"])
        if not(type(n) is int and type(k) is int and 1<=k<=n<=64 and 0<=b<1 and b<F(k,n)):
            raise ValueError("need 1<=cut<=degree<=64 and 0<=threshold<cut/degree")
        p=threshold_polynomial(n,k)
        polys.append(p)
        eps.append(evaluate(p,b))
    termsize=prod(sum(v!=0 for v in p) for p in polys)
    if termsize>131072:
        raise ValueError("joint polynomial too large; split the criteria or use lower degrees")
    return polys,eps


def grade(data):
    if data.get("kind")!="externally-enclosed-joint-phase-moments":
        raise ValueError("expected externally-enclosed-joint-phase-moments")
    polys,eps=prepare(data["criteria"])
    n=len(polys)
    moments={}
    for powers,l,h in data["moments"]:
        if not isinstance(powers,list) or len(powers)!=n or any(type(k) is not int or k<0 for k in powers):
            raise ValueError("invalid moment powers")
        lo,hi=q(l),q(h)
        key=tuple(powers)
        if not 0<=lo<=hi<=1 or key in moments:
            raise ValueError("invalid or duplicate moment enclosure")
        moments[key]=(lo,hi)
    def interval(terms):
        lo,hi=F(0),F(0)
        for key,c in terms:
            if key not in moments:
                return None
            l,h=moments[key]
            lo+=min(c*l,c*h)
            hi+=max(c*l,c*h)
        if hi<0 or lo>1:
            raise ValueError("moment enclosures incompatible with a [0,1] test")
        return max(F(0),lo), min(F(1),hi)

    by_marginal=[]
    for i,p in enumerate(polys):
        terms=[(tuple(k if j==i else 0 for j in range(n)),c) for k,c in enumerate(p) if c]
        val=interval(terms)
        by_marginal.append(max(F(0),(val[0]-eps[i])/(1-eps[i])) if val else F(0))
    union=max(F(0),sum(by_marginal)-len(polys)+1)
    support=[[(k,c) for k,c in enumerate(p) if c] for p in polys]
    joint=interval((tuple(v[0] for v in row),prod(v[1] for v in row)) for row in product(*support))
    e=max(eps)
    direct=max(F(0),(joint[0]-e)/(1-e)) if joint else F(0)
    mass=max(direct,union)
    return {"status":"certified_common_phase_for_finite_tests" if mass>0 else "inconclusive",
            "joint_selector_mean":list(map(str,joint)) if joint else None,
            "joint_mass_lower":str(direct),"union_bound_mass_lower":str(union),
            "common_phase_mass_lower":str(mass),"individual_mass_lowers":list(map(str,by_marginal)),
            "scope":"conditional on same-law central moments and [0,1] contrast normalization; finite tests only",
            "provenance":data.get("provenance")}


def trial(atoms,include_joint=True):
    criteria=[{"degree":8,"cut":4,"threshold":"1/4"}]*2
    polys,_=prepare(criteria)
    rows=[]
    for powers in product(*(range(len(p)) for p in polys)):
        if powers==(0,0):
            continue
        if sum(k!=0 for k in powers)>1 and not include_joint:
            continue
        val=sum(w*prod(q(x)**k for x,k in zip(site,powers)) for site,w in atoms)
        rows.append([list(powers),str(val),str(val)])
    return grade({"kind":"externally-enclosed-joint-phase-moments","criteria":criteria,
                 "moments":rows,"provenance":"exact discrete phase control; not Wilson"})


def control():
    disjoint=trial([((1,0),F(1,2)),((0,1),F(1,2))])
    shared=trial([((1,1),F(1,2)),((0,0),F(1,2))])
    marginal=trial([((1,1),F(9,10)),((0,0),F(1,10))],False)
    assert all(F(x)>0 for x in disjoint["individual_mass_lowers"])
    assert disjoint["status"]=="inconclusive"
    assert shared["status"]==marginal["status"]=="certified_common_phase_for_finite_tests"
    assert shared["joint_selector_mean"]==["1/2","1/2"] and marginal["joint_selector_mean"] is None
    return {"disjoint":disjoint,"shared":shared,"only_marginals":marginal}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--manifest",type=Path)
    g.add_argument("--control",action="store_true")
    a=p.parse_args()
    try:
        print(json.dumps(control() if a.control else grade(json.loads(a.manifest.read_text())),indent=2))
    except (ArithmeticError,KeyError,OSError,TypeError,ValueError) as e:
        p.error(str(e))
