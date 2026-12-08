"""Exact finite-law checker for conditional screening and spatial variance factorization.

A successful finite table check is not an isotropic Wilson or continuum proof.
"""
from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from gram_audit import _psd_exact
from spectral_ledger import bessel_interval


def frac(x):
    if isinstance(x,F):
        return x
    if type(x) is bool or not isinstance(x,(str,int,Decimal)):
        raise ValueError("exact fractions required; floating simulation data are not enclosures")
    try:
        return F(x)
    except (ValueError,ZeroDivisionError) as e:
        raise ValueError("invalid exact rational") from e


def outer(p):
    return [[a*b for b in p] for a in p]


def diagonal(p):
    return [[v if i==k else F(0) for k in range(len(p))] for i,v in enumerate(p)]


def minus(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


def scale(c,a):
    return [[c*x for x in r] for r in a]


def add(a,b):
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]


def conditional_forms(rows):
    """Rows R=P(U=u,Y=y | fix). Return Var(U) and Var(E[f(U)|Y])."""
    p=[sum(row) for row in rows]
    py=list(map(sum,zip(*rows)))
    p2=outer(p)
    predictor=[[sum(a*b/m for a,b,m in zip(r,s,py) if m)
                for s in rows] for r in rows]
    return minus(diagonal(p),p2),minus(predictor,p2)


def squared_norm_at_most(rows,rho2):
    v,g=conditional_forms(rows)
    return _psd_exact(minus(scale(rho2,v),g))


def grade(data):
    if not isinstance(data,dict) or data.get("kind")!="exact-stationary-joint-law":
        raise ValueError("supply an exact-stationary-joint-law; sampled Wilson tables are not proof inputs")
    states=data.get("states")
    if not isinstance(states,list) or not 2<=len(states)<=32:
        raise ValueError("provide 2..32 discrete states")
    if not isinstance(states[0],list) or not states[0]:
        raise ValueError("states must be nonempty coordinate arrays")
    d=len(states[0]);n=len(states)
    if any(not isinstance(s,list) or len(s)!=d or any(type(v) is not int for v in s) for s in states):
        raise ValueError("states must have same-sized integer coordinate arrays")
    if len(set(map(tuple,states)))!=n:
        raise ValueError("state rows must be distinct")
    M=data.get("joint")
    if not isinstance(M,list) or len(M)!=n or any(not isinstance(s,list) or len(s)!=n for s in M):
        raise ValueError("joint probabilities must use the ordered square state index")
    J=[[frac(x) for x in row] for row in M]
    if any(v<0 for row in J for v in row) or sum(map(sum,J))!=1:
        raise ValueError("joint table must be nonnegative and sum to one")
    if any(J[i][j]!=J[j][i] for i in range(n) for j in range(i)):
        raise ValueError("fixture must be reversible with identical endpoint law")
    p=list(map(sum,J))
    if min(p)<=0:
        raise ValueError("remove states of zero marginal probability")
    if not _psd_exact(J)["psd"]:
        raise ValueError("fixture does not represent a positive transfer")
    cover=data.get("colors")
    if not isinstance(cover,list) or not cover or len(cover)>64:
        raise ValueError("give nonempty color groups, at least one")
    if any(not isinstance(g,list) or not g or any(type(k) is not int for k in g) for g in cover):
        raise ValueError("color groups must be nonempty integer coordinate arrays")
    if any(len(set(g))!=len(g) for g in cover) or set(k for g in cover for k in g)!=set(range(d)):
        raise ValueError("color groups must cover every coordinate; overlap between colors is allowed")
    r,K=frac(data.get("rho_squared")),frac(data.get("factorization_K"))
    if not 0<=r<1 or K<=0:
        raise ValueError("require 0 <= rho_squared < 1 and factorization_K > 0")
    var=minus(diagonal(p),outer(p))
    sum_block=[[F(0)]*n for _ in range(n)]
    all_pass=True
    outputs=[]
    for g in cover:
        complement=[k for k in range(d) if k not in g]
        groups={}
        for i,s in enumerate(states):
            groups.setdefault(tuple(s[k] for k in complement),[]).append(i)
        first_failure=None
        for outside,idx in groups.items():
            w=sum(p[i] for i in idx)
            tab=[[v/w for v in J[i]] for i in idx]
            check=squared_norm_at_most(tab,r)
            if not check["psd"] and first_failure is None:
                first_failure={"outside":list(outside),"state_indices":idx,
                               "witness":check["negative_witness"],
                               "quadratic_form":check["quadratic_form"]}
            for i in idx:
                sum_block[i][i]+=p[i]
                for j in idx:
                    sum_block[i][j]-=p[i]*p[j]/w
        all_pass=all_pass and first_failure is None
        outputs.append({"active_coordinates":g,"conditioned_fibers":len(groups),
                        "screening_verified":first_failure is None,"first_failure":first_failure})
    stat=_psd_exact(minus(scale(K,sum_block),var))
    norm2=None
    if all_pass and stat["psd"]:
        norm2=1-(1-r)/(len(cover)*K)
        assert 0<=norm2<1 and squared_norm_at_most(J,norm2)["psd"]
    robust=None
    if "external_relative_ratio" in data:
        bounds=data["external_relative_ratio"]
        if not isinstance(bounds,list) or len(bounds)!=2:
            raise ValueError("external relative ratio is [lower, upper]")
        a,b=map(frac,bounds)
        if not 0<a<=1<=b:
            raise ValueError("relative law bounds require 0 < lower <= 1 <= upper")
        conditional=1-(1-norm2)*(a/b)**2 if norm2 is not None else None
        robust={"if_exact_relative_law_bounds_supplied_independently":[str(a),str(b)],
                "retained_margin_factor":str((a/b)**2),
                "conditional_transfer_norm_squared_upper":str(conditional) if conditional is not None else None,
                "note":"The tool does not infer an actual relative law bound from samples."}
    return {"scope":"finite supplied joint law only; no reconstruction or statement about actual continuum Wilson",
            "overlapping_colors":sum(map(len,cover))>d,
            "dynamic_screening_verified":all_pass,"colors":outputs,"static_factorization":stat,
            "certified_transfer_norm_squared_upper":str(norm2) if norm2 is not None else None,
            "relative_transfer_if_supplied_bounds_verified":robust,
            "universal_mass_gap_certificate":False}


def product_law(n,lam):
    states=list(product((0,1),repeat=n))
    k=lambda a,b: ((1+lam) if a==b else (1-lam))/2
    from math import prod
    J=[[F(1,2**n)*prod(k(a,b) for a,b in zip(x,y)) for y in states] for x in states]
    return [list(s) for s in states],J


def locked_law(eps):
    """Two spins with rare disagreement, random-scan update and shared alignment."""
    x=[[0,0],[0,1],[1,0],[1,1]]
    p=[(1-eps)/2,eps/2,eps/2,(1-eps)/2]
    J=[[sum(p[i]*p[j] for k in (0,1) if r[k]==s[k]) for j,s in enumerate(x)] for i,r in enumerate(x)]
    return x,J


def witness_ratio(states,J,v):
    p=list(map(sum,J))
    num=sum(J[i][j]*v[i]*v[j] for i in range(len(p)) for j in range(len(p)))
    den=sum(w*a*a for w,a in zip(p,v))
    assert sum(w*a for w,a in zip(p,v))==0 and den>0
    return num/den


def electric_anchor():
    # In temporal gauge at zero spatial coupling the vacuum is product Haar.
    # The single-link norm on constants' complement is I_2/I_1; all other
    # spins are smaller. Independent parallel links tensorize the norm.
    out=[]
    budget=10**10
    for N in (2,8,32,128):
        a,b=bessel_interval(2,F(N),N+28)
        c,d=bessel_interval(1,F(N),N+28)
        lo,hi=(a/d)**(2*N),(b/c)**(2*N)
        rounded_lower=F((lo*budget).__floor__(),budget)
        rounded_upper=F((hi*budget).__ceil__(),budget)
        assert 0<rounded_lower<=lo<=hi<=rounded_upper<1
        out.append({"beta_temporal":N,"elapsed_steps":N,"fixed_physical_lag":1,
                    "single_link_screening_squared_interval":[str(rounded_lower),str(rounded_upper)],
                    "product_screening_squared_upper":str(rounded_upper),
                    "independent_link_count_limit":None})
    return {"gauge_group":"SU2","beta_spatial":0,"static_factorization_K":1,
            "stationary_extension":"product Haar on independent links, then restrict to gauge-invariant states",
            "scope":"solvable anisotropic Wilson anchor only","bounds":out}


def interacting_square_anchor():
    # β_t=N, β_s=κ/N, κ=1/8, a_t=1/N; an actual single Wilson square.
    # SU2 characters obey |χ_d|<=d. The Bessel adjacent-ratio inequality
    # bounds c_d^(4N) <= (1/81)^(d-1) on every temporal mesh.
    x=F(1,81)
    eps=(1+x)/(1-x)**3-1
    assert eps==F(13001,256000)
    kappa=F(1,8)
    eta=(1-2*kappa)*(1-eps)/(1+eps)
    # Two Wilson squares sharing one link: seven independent electric
    # link kernels, with both overlapping magnetic weights reinstated.
    x2=F(1,3**8)
    eps2=(1+x2)/(1-x2)**3-1
    k2=F(1,128);tau2=8;links=7;faces=2
    eta2=(1-2*tau2*k2*faces)*((1-eps2)/(1+eps2))**links
    lower=F((eta2*10**8).__floor__(),10**8)
    assert F(7,10)<lower<=eta2
    return {"beta_spatial_trajectory":"1/(8*N)","beta_temporal_trajectory":"N",
            "physical_lag":1,"electric_heat_kernel_sup_deviation_upper":str(eps),
            "row_minorization_lower":str(eta),"screening_norm_squared_upper":str(1-eta),
            "scope":"interacting fixed-size SU2 Wilson benchmarks, all temporal refinements; no volume extrapolation",
            "two_touching_plaquettes":{"physical_lag":tau2,"beta_spatial_trajectory":"1/(128*N)",
                                      "link_count":links,"plaquette_count":faces,
                                      "minorization_lower_rounded_down":str(lower),
                                      "screening_squared_upper_rounded_up":str(1-lower)}}


def phase_split_disproof_control():
    rows=[]
    for n in (4,8,16,32):
        eps=F(1,n)
        s,j=locked_law(eps)
        v=[2*(x+y-1) for x,y in s]
        ratio=witness_ratio(s,j,v)
        assert ratio==1-eps
        assert sum(sum(row)*a*a for row,a in zip(j,v))==4*(1-eps)
        rows.append({"eps":str(eps),"nonzero_mixture_variance":str(4*(1-eps)),
                     "apparent_soft_transfer":str(ratio)})
    # At eps=0 the supported aligned spins are a static phase bit. Taking
    # an independent spin channel with eigenvalue 1/2 leaves something
    # nontrivial in each selected phase. The phase bit is not an excitation.
    assert locked_law(F(0))[1][0][3]==0
    return {"approximants":rows,"limiting_phase_bit_transfer":"1",
            "selected_phase_centered_phase_bit_norm":"0",
            "selected_phase_excitation_transfer":"1/2",
            "scope":"toy limit: closing regulator eigenvalue becomes a vacuum label, not a nonzero spectral witness"}


def controls():
    def make(states,J,m,r,K,g):
        return dict(kind="exact-stationary-joint-law",description=m,states=states,joint=J,
                    rho_squared=r,factorization_K=K,colors=g)
    s,j=product_law(4,F(3,4))
    g=grade({**make(s,j,"independent spin channel",F(9,16),1,[[0,2],[1,3]]),
             "external_relative_ratio":["9/10","11/10"]})
    assert g["certified_transfer_norm_squared_upper"]=="25/32"
    assert witness_ratio(s,j,[2*x[0]-1 for x in s])==F(3,4)
    eps=F(1,50)
    s,j=locked_law(eps)
    b=grade(make(s,j,"rare disagreement",F(1,2),1,[[0],[1]]))
    assert b["dynamic_screening_verified"] and not b["static_factorization"]["psd"]
    exact=witness_ratio(s,j,[2*(x+y-1) for x,y in s])
    assert exact==1-eps
    c=grade(make(s,j,"rare disagreement, sufficient static budget",F(1,2),1/(2*eps),[[0],[1]]))
    assert c["certified_transfer_norm_squared_upper"]=="99/100"
    u,_=product_law(2,F(0))
    J=[[eps/16+((1-eps)/4 if i==j else 0) for j in range(4)] for i in range(4)]
    f=grade(make(u,J,"uniform slice, almost frozen transfer",F(9,16),1,[[0],[1]]))
    assert not f["dynamic_screening_verified"] and f["static_factorization"]["psd"]
    assert witness_ratio(u,J,[2*x[0]-1 for x in u])==1-eps
    return {"product_transfer":{"known_transfer_norm":"3/4","bound":g["certified_transfer_norm_squared_upper"],
                              "relative_margin_check":g["relative_transfer_if_supplied_bounds_verified"]},
            "static_failure":{"screening_passed":True,"static_passed":False,"true_slow_ratio":str(exact),
                              "needed_K":str(1/(2*eps)),"static_witness":b["static_factorization"]["negative_witness"]},
            "dynamic_failure":{"screening_passed":False,"static_passed":True,"true_slow_ratio":str(1-eps),
                               "failed_fiber":f["colors"][0]["first_failure"]},
            "phase_split_disproof_control":phase_split_disproof_control(),
            "electric_Wilson_anchor":electric_anchor(),
            "interacting_square_Wilson_anchor":interacting_square_anchor(),
            "scope":"exact finite controls, not actual weak-isotropic Wilson evidence"}


def add_arguments(p):
    p.add_argument("manifest",type=Path,nargs="?")
    p.add_argument("--control",action="store_true")


def run_from_args(args):
    if args.control:
        return controls()
    if not args.manifest:
        raise ValueError("supply an exact manifest or --control")
    return grade(json.loads(args.manifest.read_text(),parse_float=Decimal))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2))
    except (ValueError,OSError) as e:
        p.error(str(e))
