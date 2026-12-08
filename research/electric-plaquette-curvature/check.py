"""Exact curvature and incidence checks for electric-anchor Wilson controls."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from spectral_ledger import bessel_interval


def shifted(x,i,L):
    y=list(x)
    y[i]=(y[i]+1)%L
    return tuple(y)


def incidence(L):
    assert L>=5
    plaquettes=[]
    index=defaultdict(set)
    for x in product(range(L),repeat=3):
        for i,j in combinations(range(3),2):
            p={(x,i),(x,j),(shifted(x,i,L),j),(shifted(x,j,L),i)}
            n=len(plaquettes)
            plaquettes.append(p)
            for e in p:
                index[e].add(n)
    assert len(plaquettes)==len(index)==3*L**3
    assert {len(ps) for ps in index.values()}=={4}
    count=defaultdict(int)
    for ps in index.values():
        for p,q in combinations(ps,2):
            count[p,q]+=1
    assert set(count.values())=={1}
    deg=defaultdict(int)
    for p,q in count:
        deg[p]+=1
        deg[q]+=1
    assert set(deg.values())=={12}
    return {"spatial_side":L,"neutral_first_shell_plaquettes":len(plaquettes),"adjacency_degree":12}


def ratio_interval(n,b):
    terms=int(b)+32
    a,b1=bessel_interval(n,F(b),terms)
    c,d=bessel_interval(1,F(b),terms)
    return a/d,b1/c


def sq(t):
    return t[0]**2,t[1]**2


def quart(t):
    return sq(sq(t))


def xx(a,b):
    return a[0]*b[0],a[1]*b[1]


def quot(a,b):
    return (a[0]/b[1],a[1]/b[0])


def fm(r):
    assert 0<=r[0]<=r[1]<1
    return tuple((1+x)/(1-x) for x in r)


def linear(*terms):
    return tuple(sum(c*v[i if c>0 else 1-i] for c,v in terms) for i in (0,1))


def finite_beta(beta):
    c,u=ratio_interval(2,beta),ratio_interval(3,beta)
    r=quart(c)
    a=linear((F(1,4),fm(r)),(-F(1,8),fm(quot(quart(u),r))))
    b=linear((F(1,8),fm(r)),(-F(1,32),fm(sq(c))),(-F(3,32),fm(xx(sq(c),u))))
    collective=linear((1,a),(24,b))
    assert a[0]>0 and b[1]<0
    assert collective[0]>0 if beta==1 else collective[1]<0
    def display(x):
        return float(sum(x)/(2*beta))
    return {"beta_temporal":beta,"isolated_physical_coefficient_display":display(a),
            "shared_edge_physical_coefficient_display":display(b),
            "collective_physical_coefficient_display":display(collective),
            "collective_sign_verified":"positive" if beta==1 else "negative"}


if __name__=="__main__":
    a=F(1,4)*(2/F(6)-1/F(10))
    b=F(1,24)-F(1,4)*(F(1,4)/3+F(3,4)/7)
    assert (a,b,a+24*b)==(F(7,120),-F(1,168),-F(71,840))
    print(json.dumps({"incidence":[incidence(L) for L in (5,6,8)],
                      "physical_time_limit":{"isolated":str(a),"shared_edge":str(b),
                                             "collective":str(a+24*b)},
                      "discrete":[finite_beta(b) for b in (1,2,4,64,128)]},indent=2))
