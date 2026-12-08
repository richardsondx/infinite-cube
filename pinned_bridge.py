"""Pinned SU(2) shear bridge: nonlinear stationary check, not vacuum sampling."""
from __future__ import annotations
import argparse
import json
import math
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def linear(L,n):
    if not 4<=L<=512 or not 1<=n<=512:
        raise ValueError("require 4 <= L <= 512 and 1 <= n <= 512")
    x=np.arange(L)
    v=np.cos(2*np.pi*x/L)
    alpha=2*math.asinh(math.sin(math.pi/L))
    # Preserve ratios for large n*alpha (no cosh overflow).
    t=np.arange(2*n+1)
    y=np.abs(t-n)*alpha
    top=n*alpha
    f=np.exp(y-top)*(1+np.exp(-2*y))/(1+math.exp(-2*top))
    return v, f

def stationary(L,n,e):
    if not 0<e<=.5:
        raise ValueError("amplitude must be in (0,0.5]")
    if (2*n-1)*L>50000:
        raise ValueError("nonlinear check limited to 50000 scalar unknowns")
    v,f=linear(L,n)
    y=e*f[:,None]*v
    index=np.arange((2*n-1)*L).reshape(2*n-1,L)
    edges=[
        (y[1:-1]-y[:-2], index[1:].ravel(), index[:-1].ravel()),
        (y[1:-1]-y[2:], index[:-1].ravel(), index[1:].ravel()),
    ]
    def diffs(a):
        b=a[1:-1]
        return b-a[:-2],b-a[2:],b-np.roll(b,1,axis=1),b-np.roll(b,-1,axis=1)
    zz=index.ravel()
    ys=y[1:-1]
    for it in range(15):
        z=diffs(y)
        r=sum(np.sin(x) for x in z)
        residual=float(np.max(np.abs(r)))
        if residual<1e-13:break
        c=[np.cos(x) for x in z]
        rr=np.concatenate([zz,edges[0][1],edges[1][1],zz,zz])
        cc=np.concatenate([zz,edges[0][2],edges[1][2],np.roll(index,1,axis=1).ravel(),np.roll(index,-1,axis=1).ravel()])
        xx=np.concatenate([sum(c).ravel(),-c[0][1:].ravel(),-c[1][:-1].ravel(),-c[2].ravel(),-c[3].ravel()])
        J=coo_matrix((xx,(rr,cc)),shape=(len(zz),len(zz))).tocsr()
        ys-=spsolve(J,r.ravel()).reshape(ys.shape)
    else:raise ArithmeticError("stationary check did not converge")
    norms=float(v@v)
    mode=float(y[n]@v)/(e*norms)
    pla=np.roll(y[n],-1)-y[n]
    p0=np.roll(y[0],-1)-y[0]
    peak=float(np.max(np.abs(pla))/np.max(np.abs(p0)))
    return {"L":L,"half_slab_steps":n,"endpoint_amplitude":e,
            "linear_retention":float(f[n]),"nonlinear_mode_retention":mode,
            "midpoint_to_endpoint_max_plaquette_angle":peak,
            "mode_error":abs(mode-float(f[n])),"stationary_residual_infinity":residual,
            "newton_iterations":it,
            "scope":"nonlinear stationary shear check; small-amplitude fixed-geometry concentration, not Wilson vacuum or continuum spectrum"}
def sweep():
    rows=[]
    for L in [4,8,16,32,64]:
        for n in [1,2,4,8]:
            for e in [.00625,.025,.1,.25]:
                row=stationary(L,n,e)
                rows.append(row)
                assert row['stationary_residual_infinity']<1e-11
                if e<=.025: assert row['mode_error']<.002
    return {"cases":len(rows),"max_small_amplitude_mode_error":max(x["mode_error"] for x in rows if x["endpoint_amplitude"]<=.025),"rows":rows}
def persistence_control():
    # Order good,bad. S=P M_bad P. All arithmetic here is rational.
    P=[[F(49,50),F(1,50)],[F(9,50),F(41,50)]]
    S=[[P[i][1]*P[1][j] for j in range(2)] for i in range(2)]
    mat=lambda x:[sum(a*b for a,b in zip(row,x)) for row in S]
    r1=mat([F(1),F(1)])
    r2=mat(r1)
    eta=F(3,4)
    w=[1+r/eta for r in r1]
    assert max(r1)>eta and max(r2)<eta**2
    assert all(a<=eta*b for a,b in zip(mat(w),w))
    single_bridge=P[1][1]**2/sum(P[1][j]*P[j][1] for j in range(2))
    return {"bridge_bad_to_bad_probability":str(single_bridge),"max_one_check":str(max(r1)),
            "max_two_check":str(max(r2)),"weighted_bound":str(eta),"exact_S_norm":str(S[0][0]+S[1][1]),
            "scope":"exact finite reversible control, not Wilson"}
def add_arguments(p):
    p.add_argument('--side',type=int,default=8);p.add_argument('--half-slab',type=int,default=2)
    p.add_argument('--amplitude',type=float,default=.025);p.add_argument('--sweep',action='store_true')
def run_from_args(a):
    r=sweep() if a.sweep else stationary(a.side,a.half_slab,a.amplitude)
    return {**r,'persistence_control':persistence_control()}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);add_arguments(p)
    print(json.dumps(run_from_args(p.parse_args()),indent=2))
