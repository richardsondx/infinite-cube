"""Exact controls for weak-isotropic Wilson proof and counterexample gates."""
from fractions import Fraction as F
import json


def band_witness(moments, q, errors=None):
    """Scalar selected-limit form on a fixed coefficient-unit word combination.

    Each supplied error must be a rigorous absolute bound for the corresponding
    scalar moment, not a Monte Carlo standard error. No vacuum subtraction.
    """
    if len(moments)!=4 or not 0<q<1:
        raise ValueError("require four moments and q in (0,1)")
    c=(-q,1+2*q,-(2+q),F(1))
    value=sum(a*b for a,b in zip(c,moments))
    reserve=None
    if errors is not None:
        if len(errors)!=4 or any(x<0 for x in errors):
            raise ValueError("require four nonnegative absolute errors")
        reserve=sum(abs(a)*b for a,b in zip(c,errors))
    return value,reserve


def collapse(n, q=F(3,4)):
    # Two exactly normalized states. v = (-u,1) cancels the fast direction.
    r=F(1,2); lam=1-F(1,n)
    u,w=F(n*n-1,n*n+1),F(2*n,n*n+1)
    assert u*u+w*w==1
    g=[[[r**j,u*r**j],[u*r**j,u*u*r**j+w*w*lam**j]] for j in range(4)]
    moments=[u*u*a[0][0]-2*u*a[0][1]+a[1][1] for a in g]
    value,reserve=band_witness(moments,q,[F(1,10**8)]*4)
    assert moments[0]==w*w and moments[1]/moments[0]==lam
    assert value==w*w*(1-lam)**2*(lam-q)>0
    return {"n":n,"smallest_gram_eigenvalue":str(1-u),"raw_ratio":str(lam),
            "filtered_margin":str(value),"filtered_margin_decimal":float(value),
            "clears_illustrative_error":value>reserve}


def good_dirichlet():
    # Reversible stationary path law with different rejection by endpoint.
    J=[[F(3,8),F(1,8)],[F(1,8),F(3,8)]]
    weights=[[F(1,2),F(3,4)],[F(3,4),F(1)]]
    G=[[J[i][j]*weights[i][j] for j in range(2)] for i in range(2)]
    f=(F(1),F(-1))
    inner=lambda M: sum(f[i]*f[j]*M[i][j] for i in range(2) for j in range(2))
    diagonal=lambda M: sum(f[i]**2*M[i][j] for i in range(2) for j in range(2))
    full=diagonal(J)-inner(J)
    good=diagonal(G)-inner(G)
    wrong=diagonal(J)-inner(G)
    assert full/2<=good<=full and wrong>full
    return {"true_defect":str(full),"good_defect":str(good),"wrong_unmatched_marginal":str(wrong)}


def stats_control():
    eps=F(1,10000)
    no_flip=(1-eps)**31
    assert no_flip>F(99,100)  # Any block jackknife is zero on this trajectory.
    # Explicit two-state equilibrium IID pair check: X has uniform sign,
    # Y has conditional sign flip probability eps.
    law=[(x,s*x,p/2) for x in (-1,1) for s,p in ((1,1-eps),(-1,eps))]
    q=F(3,4)
    z=lambda u,w:q*F(u*u+w*w,4)-F(u*w,2)
    values=[(z(x-a,y-b),p*r) for x,y,p in law for a,b,r in law]
    assert sum(v*p for v,p in values)==q-(1-2*eps)
    assert max(v for v,_ in values)-min(v for v,_ in values)==4
    return {"no_flip_probability":float(no_flip),"contrast_expected_exact":str(q-(1-2*eps)),
            "replica_contrast_range":4,"jackknife_coverage_claim":False}


def haar_innovation():
    # Four coordinate axes of unit quaternions, both signs. This quadrature has
    # the Haar first/second moments and integrates the square of a multiaffine
    # word exactly, not arbitrary Wilson observables.
    pts=[tuple(s*int(i==j) for i in range(4)) for j in range(4) for s in (-1,1)]
    a,b,c=F(7,3),F(-1,2),F(2,5)
    vals=[a*x[0]+b*y[2]+c*x[1]*y[3] for x in pts for y in pts]
    avg=sum(vals)/len(vals)
    var=sum((v-avg)**2 for v in vals)/len(vals)
    expected=a*a/4+b*b/4+c*c/16
    assert avg==0 and var==expected
    return {"haar_multiaffine_variance":str(var),"tensor_covariance_prediction":str(expected)}


if __name__=="__main__":
    # Spectral mask kills even a nonunique vacuum, and detects a positive band.
    q=F(3,4)
    blend=lambda lam:[F(1,2)*(1+lam**j) for j in range(4)]
    assert band_witness(blend(F(7,8)),q)[0]==F(1,1024)
    assert band_witness(blend(F(1,2)),q)[0]<0
    assert band_witness([F(1)]*4,q)[0]==0
    print(json.dumps({"collapse":[collapse(n) for n in (8,32,128,512)],
                      "good_path":good_dirichlet(),"hinges":haar_innovation(),"sampling":stats_control()},indent=2))
