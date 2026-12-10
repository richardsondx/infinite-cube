"""Floating-point calibration on actual SU(2) compact-square operators.
No certificate for truncation, no claim about growing boxes.
Diagonalizes T in the isospectral electric-half-factor representation.
"""
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
from scipy.special import roots_legendre

def mark(beta,fac):
    n=np.arange(int(fac*beta**.5)+1)
    x,w=roots_legendre(max(128,3*len(n)))
    x=(x+1)*np.pi/2; w=w*np.pi/2
    H=np.sin((n[:,None]+1)*x)*np.sqrt(2/np.pi*w)
    u=beta*(1-np.cos(x))
    chi=ive(n+1,beta)
    r=chi/chi[0]; z=r*r
    # D_electric^1/2 = r_n^2, W=e^(-beta(1-cos theta)).
    A=z[:,None]*H
    T=(A*np.exp(-u))@A.T
    dlog=beta*(0.5*(ive(n,beta)+ive(n+2,beta))/chi
             -0.5*(ive(0,beta)+ive(2,beta))/chi[0])
    ev,vec=eigh(T,subset_by_index=[len(n)-2,len(n)-1])
    # Recover left singular vectors = eigenfunctions of the *physical*
    # endpoint-ordered operator M E M, in weighted quadrature.
    left=np.exp(-u/2)[:,None]*(A.T@vec)/np.sqrt(ev)
    us=-0.5*(1+ev[0]/ev[1])*(left[:,0]@(u*left[:,1]))
    ut=np.sqrt(ev[0]/ev[1])*(vec[:,0]@((4*dlog)*vec[:,1]))
    return ev[0]/ev[1], np.array([us,ut])

for b in (4,16,64,256,1024):
    r,v=mark(b,5); r2,v2=mark(b,7)
    assert abs(r-r2)<1e-8
    assert np.max(abs(np.outer(v,v)-np.outer(v2,v2)))<1e-8
    ratio=(v2[1]-v2[0])/sum(v2)
    print(b,f'{r2:.10f}', f'{ratio:.9f}', 'second eigenvalue ratio, signed opposite/same mark ratio')
assert abs(ratio+0.5)<0.002
assert abs(sum(v2)**2-3/8*(1-r2)**2)<0.001
