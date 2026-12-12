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


def positive_energy_test(states, J, q):
    """Compare T to q on range(I-T), excluding every stationary direction."""
    if not 0 < q < 1:
        raise ValueError("positive_energy_q must lie strictly between zero and one")
    p = list(map(sum, J))
    n = len(p)
    columns = [[F(i == j) - J[i][j]/p[i] for i in range(n)] for j in range(n)]
    form = minus(scale(q, diagonal(p)), J)
    images = [[sum(a*b for a, b in zip(row, v)) for row in form] for v in columns]
    compressed = [[sum(a*b for a, b in zip(v, w)) for w in images] for v in columns]
    audit = _psd_exact(compressed)
    result = {"q": str(q), "nonstationary_space_nonzero": any(map(any, columns)),
              "all_nonstationary_ratios_at_most_q": audit["psd"]}
    if not audit["psd"]:
        coeff = list(map(frac, audit["negative_witness"]))
        v = [sum(a*b for a, b in zip(row, coeff)) for row in zip(*columns)]
        # One transfer step suppresses faster modes and preserves range(I-T).
        v = [sum(a*b for a, b in zip(row, v))/w for row, w in zip(J, p)]
        radius = max(map(abs, v))
        v = [x/radius for x in v]
        ratio = witness_ratio(states, J, v)
        assert q < ratio < 1
        result.update(state_values=list(map(str, v)),
                      norm_squared=str(sum(w*x*x for w, x in zip(p, v))),
                      transfer_quotient=str(ratio), normalized_defect=str(1-ratio))
    return result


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
            "positive_energy_test":(positive_energy_test(states, J, frac(data["positive_energy_q"]))
                                    if "positive_energy_q" in data else None),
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


def separator_audit(data):
    """Check nested conditional variances on one supplied exact joint law.

    Each atom is [X, I, W, Y, probability]: state, initial inactive exterior,
    separator, full future wall. State/observation labels are integer IDs;
    splitting observation classes requires changing the input law.
    """
    if not isinstance(data, dict) or data.get("kind") != "exact-separator-joint-law":
        raise ValueError("supply exact-separator-joint-law; sampled tables cannot certify this bound")
    def exact(x):
        if isinstance(x, Decimal):
            raise ValueError("use quoted exact rationals, not decimal JSON numbers")
        return frac(x)

    eta, sigma = map(exact, (data.get("retention_floor"), data.get("screening_floor")))
    if not (0 < eta <= 1 and 0 < sigma <= 1):
        raise ValueError("retention and screening floors must be in (0,1]")
    atoms = data.get("atoms")
    if not isinstance(atoms, list) or not 2 <= len(atoms) <= 16384:
        raise ValueError("provide 2..16384 atoms")
    rows = []
    for a in atoms:
        if not isinstance(a, list) or len(a) != 5 or any(type(k) is not int for k in a[:4]):
            raise ValueError("atoms must be [integer X, I, W, Y, exact probability]")
        p = exact(a[4])
        if p <= 0:
            raise ValueError("remove zero atoms; probabilities must be positive")
        rows.append((*a[:4], p))
    if sum(r[-1] for r in rows) != 1:
        raise ValueError("joint law must sum to one")
    states = sorted({r[0] for r in rows})
    if not 2 <= len(states) <= 32:
        raise ValueError("provide 2..32 source states")
    # The inactive exterior is a projection of the initial state.
    outside = {}
    for x, i, w, y, p in rows:
        if outside.setdefault(x, i) != i:
            raise ValueError("X must determine the initial inactive exterior I")
    index = {x: j for j, x in enumerate(states)}
    n = len(states)

    def cov(columns):
        groups = {}
        for row in rows:
            key = tuple(row[j] for j in columns)
            counts = groups.setdefault(key, {})
            k = index[row[0]]
            counts[k] = counts.get(k, F(0)) + row[-1]
        a = [[F(0)] * n for _ in states]
        for counts in groups.values():
            mass = sum(counts.values())
            for j, p in counts.items():
                a[j][j] += p
                for k, q in counts.items():
                    a[j][k] -= p*q/mass
        return a

    A, B, C, D = (cov(cols) for cols in ((1,), (1, 2), (1, 2, 3), (1, 3)))
    keep = _psd_exact(minus(B, scale(eta, A)))
    forget = _psd_exact(minus(C, scale(sigma, B)))
    informative = any(A[j][j] > 0 for j in range(n))
    accepted = informative and keep["psd"] and forget["psd"]
    if accepted:
        assert _psd_exact(minus(D, scale(eta*sigma, A)))["psd"]
    # Direct check is diagnostic: failure of the sufficient two-gate route
    # need not imply failure of screening without the separator.
    direct = _psd_exact(minus(D, scale(eta*sigma, A)))

    def probe_report(probe):
        if not isinstance(probe, list) or len(probe) != n:
            raise ValueError("each probe must list one exact value per sorted X")
        v = list(map(exact, probe))
        a, b, c, d = (sum(v[j]*m[j][k]*v[k] for j in range(n) for k in range(n))
                      for m in (A, B, C, D))
        return {"variance_given_exterior":str(a), "variance_after_separator":str(b),
                "variance_after_separator_and_future":str(c), "variance_after_future_only":str(d),
                "retained_fraction":str(b/a) if a else None,
                "screening_fraction":str(c/b) if b else None,
                "joint_fraction":str(c/a) if a else None}

    probes = data.get("probes", [])
    if not isinstance(probes, list) or len(probes) > 64:
        raise ValueError("supply at most 64 probes")
    return {"scope":"exact supplied finite law and all functions of encoded X; no Wilson or continuum claim",
            "state_order":states, "nonzero_initial_variance":informative,
            "retention_floor":str(eta), "screening_floor":str(sigma),
            "retention":keep, "screening_given_separator":forget,
            "screening_given_separator_vacuous":not any(B[j][j] > 0 for j in range(n)),
            "certified_variance_floor_via_separator":str(eta*sigma) if accepted else None,
            "direct_full_future_at_product_floor":direct if informative else None,
            "probes":[probe_report(p) for p in probes],
            "universal_mass_gap_certificate":False}


def separator_controls():
    # W == 2 means erasure; otherwise W copies X. On erased branches
    # Y independently decides whether to copy X or erase it.
    def fixture(keep, forget):
        atoms = []
        for x in (0, 1):
            for w, y, p in ((x, x, 1-keep), (2, x, keep*(1-forget)),
                            (2, 2, keep*forget)):
                if p:
                    atoms.append([x, 0, w, y, p/2])
        return separator_audit(dict(kind="exact-separator-joint-law", atoms=atoms, probes=[[0,1]],
                                    retention_floor="1/2", screening_floor="1/2"))

    passed = fixture(F(3,4), F(2,3))
    leakage = fixture(F(1,100), F(1))
    frozen = fixture(F(1), F(1,100))
    copied = fixture(F(0), F(1))
    assert passed["certified_variance_floor_via_separator"] == "1/4"
    assert leakage["screening_given_separator"]["psd"] and not leakage["retention"]["psd"]
    assert frozen["retention"]["psd"] and not frozen["screening_given_separator"]["psd"]
    assert copied["screening_given_separator_vacuous"] and copied["probes"][0]["screening_fraction"] is None
    collective = separator_audit(dict(kind="exact-separator-joint-law",
        atoms=[[2*x+y,0,x^y,0,"1/4"] for x,y in product((0,1), repeat=2)],
        probes=[[0,0,1,1],[0,1,0,1],[0,1,1,0]],
        retention_floor="1/2", screening_floor="1/2"))
    assert [p["retained_fraction"] for p in collective["probes"]] == ["1","1","0"]
    assert not collective["retention"]["psd"] and collective["direct_full_future_at_product_floor"]["psd"]
    return {"healthy":passed,"separator_leakage":leakage,"future_recovers_state":frozen,
            "separator_copies_state":copied,"collective_parity_leakage":collective}


def transmitted_audit(data):
    """Certify a finite-law direct correlation cap with a separator channel.

    Atom entries are [X, I, W, Y, mass], where X determines exterior I.
    r bounds conditional maximal correlation (uniformly or via averaging
    its squared residual-form inequality for the source) and b bounds
    the maximal correlation of a synthetic channel X -> W -> Y. For
    unit conditional variances, write u,v for the fractions explained by
    W. The conditional-covariance term is <= r sqrt((1-u)(1-v)), and
    the synthetic term is <= min(sqrt(uv), b). Their sum is at most
    r + (1-r)b because sqrt((1-u)(1-v)) <= 1-sqrt(uv).
    """
    if not isinstance(data,dict) or data.get("kind")!="exact-transmitted-joint-law":
        raise ValueError("supply exact-transmitted-joint-law; samples are not proof inputs")
    def exact(x):
        if isinstance(x,Decimal):
            raise ValueError("use quoted exact rationals, not decimal JSON numbers")
        return frac(x)

    r,b=map(exact,(data.get("within_separator_rho"),data.get("transmitted_rho")))
    if not 0<=r<=1 or not 0<=b<=1:
        raise ValueError("require unsquared correlation caps in [0,1]")
    atoms=data.get("atoms")
    if not isinstance(atoms,list) or not 2<=len(atoms)<=16384:
        raise ValueError("provide 2..16384 atoms")
    fibers={}
    outside={}
    total=F(0)
    for row in atoms:
        if not isinstance(row,list) or len(row)!=5 or any(type(v) is not int for v in row[:4]):
            raise ValueError("atoms must be [integer X, I, W, Y, exact probability]")
        x,i,w,y,p=row
        p=exact(p)
        if p<=0:
            raise ValueError("remove zero atoms; probabilities must be positive")
        if outside.setdefault(x,i)!=i:
            raise ValueError("X must determine the initial inactive exterior I")
        fibers.setdefault(i,[]).append((x,w,y,p))
        total+=p
    if total!=1:
        raise ValueError("joint law must sum to one")
    if not 2<=len(outside)<=32:
        raise ValueError("provide 2..32 source states")
    cap=r+(1-r)*b
    reports=[]
    for i,rows in sorted(fibers.items()):
        X=sorted({x for x,w,y,p in rows})
        Y=sorted({y for x,w,y,p in rows})
        if len(Y)>32:
            raise ValueError("provide at most 32 future labels in each exterior fiber")
        ix={x:n for n,x in enumerate(X)}
        iy={y:n for n,y in enumerate(Y)}
        mass=sum(p for x,w,y,p in rows)
        def zeros(m,n):
            return [[F(0)]*n for _ in range(m)]
        tables={}
        for x,w,y,p in rows:
            if w not in tables:
                if len(tables)>=256:
                    raise ValueError("provide at most 256 separator labels in each exterior fiber")
                tables[w]=zeros(len(X),len(Y))
            tables[w][ix[x]][iy[y]]+=p/mass
        actual=zeros(len(X),len(Y))
        through=zeros(len(X),len(Y))
        B=zeros(len(X),len(X))
        G=zeros(len(X),len(X))
        worst_failure=None
        for w,tab in sorted(tables.items()):
            pw=sum(map(sum,tab))
            pxw=list(map(sum,tab))
            pyw=list(map(sum,zip(*tab)))
            # One common W marginal: product is conditional independence given W.
            through=add(through,[[a*c/pw for c in pyw] for a in pxw])
            actual=add(actual,tab)
            v,g=conditional_forms(scale(1/pw,tab))
            check=_psd_exact(minus(scale(r*r,v),g))
            if not check["psd"] and worst_failure is None:
                worst_failure={"separator":w,"witness":check["negative_witness"],
                               "quadratic_form":check["quadratic_form"]}
            B=add(B,scale(pw,v))
            G=add(G,scale(pw,g))
        assert list(map(sum,through))==list(map(sum,actual))
        assert list(map(sum,zip(*through)))==list(map(sum,zip(*actual)))
        avg=_psd_exact(minus(scale(r*r,B),G))
        assert worst_failure is not None or avg["psd"]
        tx=squared_norm_at_most(through,b*b)
        direct=squared_norm_at_most(actual,cap*cap)
        via=avg["psd"] and tx["psd"]
        if via:
            assert direct["psd"]
        reports.append({"exterior":i,"mass":str(mass),"source_order":X,"future_order":Y,
                        "informative":len(X)>1 and len(Y)>1,
                        "within_separator_uniform_verified":worst_failure is None,
                        "within_separator_first_failure":worst_failure,
                        "within_separator_averaged":avg,"transmitted":tx,
                        "direct_at_candidate_cap":direct,
                        "certified_via_separator":via,
                        "direct_at_candidate_cap_verified":direct["psd"],
                        "actual_J":[list(map(str,row)) for row in actual],
                        "transmitted_J":[list(map(str,row)) for row in through]})
    meaningful=any(f["informative"] for f in reports)
    return {"scope":"exact supplied finite law only; not a Wilson or continuum certificate",
            "within_separator_rho":str(r),"transmitted_rho":str(b),"candidate_direct_rho":str(cap),
            "candidate_direct_variance_floor":str(1-cap*cap),
            "certified_direct_rho_via_separator":str(cap) if meaningful and all(
                f["certified_via_separator"] for f in reports) else None,
            "certified_direct_rho_by_exact_check":str(cap) if meaningful and all(
                f["direct_at_candidate_cap_verified"] for f in reports) else None,
            "strict_screening_via_separator":cap < 1 and meaningful and all(
                f["certified_via_separator"] for f in reports),
            "fibers":reports,"universal_mass_gap_certificate":False}


def transmitted_controls():
    def law(atoms,r,b):
        return transmitted_audit(dict(kind="exact-transmitted-joint-law",atoms=atoms,
                                       within_separator_rho=r,transmitted_rho=b))
    sharp=[]
    for w,x,y in product((0,1),repeat=3):
        a,c=(F(3,4) if z==w else F(1,4) for z in (x,y))
        sharp.append([x,0,w,y,(a*c+(a if x==y else 0))/4])
    collider=[[x,0,x^y,y,F(1,4)] for x,y in product((0,1),repeat=2)]
    averaged=[]
    for w,x,y in product((0,1),repeat=3):
        p=(F(1,8) if x==y else F(0)) if w==0 else F(3,16)
        if p:
            averaged.append([x,0,w,y,p])
    s=law(sharp,F(1,2),F(1,4))
    c=law(collider,F(1),F(0))
    a=law(averaged,F(1,2),F(0))
    # For these unbiased binary X,Y and symmetric laws, the centered
    # test sign(X) gives the exact operator norm directly.
    for v,target in ((s,F(5,8)),(c,F(0)),(a,F(1,4))):
        jj=[[F(x) for x in row] for row in v["fibers"][0]["actual_J"]]
        rho=abs(jj[0][0]+jj[1][1]-jj[0][1]-jj[1][0])
        assert rho==target
        v["actual_rho"]=str(rho)
    assert s["certified_direct_rho_via_separator"]=="5/8"
    assert not a["fibers"][0]["within_separator_uniform_verified"]
    assert a["certified_direct_rho_via_separator"]=="1/2"
    assert c["certified_direct_rho_via_separator"]=="1"
    return {"sharpness":s,"collider":c,"averaged_not_uniform":a}


def add_arguments(p):
    p.add_argument("manifest",type=Path,nargs="?")
    g=p.add_mutually_exclusive_group()
    g.add_argument("--control",action="store_true")
    g.add_argument("--separator-control",action="store_true")
    g.add_argument("--transmitted-control",action="store_true")


def run_from_args(args):
    if args.control or args.separator_control or args.transmitted_control:
        if args.manifest:
            raise ValueError("a manifest cannot be combined with a control")
        return (controls() if args.control else
                separator_controls() if args.separator_control else transmitted_controls())
    if not args.manifest:
        raise ValueError("supply an exact manifest, --control, --separator-control, or --transmitted-control")
    data = json.loads(args.manifest.read_text(),parse_float=Decimal)
    if isinstance(data,dict) and data.get("kind") == "exact-separator-joint-law":
        return separator_audit(data)
    if isinstance(data,dict) and data.get("kind") == "exact-transmitted-joint-law":
        return transmitted_audit(data)
    return grade(data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2))
    except (ValueError,OSError) as e:
        p.error(str(e))
