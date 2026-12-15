"""Exact rational arithmetic for a Taylor enclosure of the 20 Wilson faces."""
from fractions import Fraction as Q
from math import lcm
def jacobi(v,j):
    out=[Q(0)]*(len(v)+1)
    for k,x in enumerate(v):
        out[k+1]+=x*Q(k+1,2*(k+j+1))
        if k: out[k-1]+=x*Q(k+2*j+1,2*(k+j+1))
    return out

def column(i,j,N,beta):
    v=[Q(0)]*i+[Q(1)]
    ans=[Q(0)]*(N+i+1)
    for k in range(N+1):
        for r,x in enumerate(v):ans[r]+=x
        v=[t*Q(beta,k+1) for t in jacobi(v,j)]
    return ans

def mul(A,B):
    cols=list(zip(*B))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in A]

def pair(A,B):
    return sum(x*y for a,b in zip(A,zip(*B)) for x,y in zip(a,b))

def run(N=20, beta=1):
    if beta not in (1,2) or N not in (20,22):
        raise ValueError("Use integer beta 1 or 2 and degree 20 or 22")
    assert N>=18 and N%2==0
    u=column(0,0,N,beta)
    a=[[x/(i+1) for i,x in enumerate(v[:N+1])] for v in (u,jacobi(u,0),jacobi(jacobi(u,0),0))]
    totals=[Q(0)]*5
    for j in range(N+1):
        m=N+1-j
        W=list(zip(*(column(i,j,N,beta)[:m] for i in range(m))))
        mats=[[[x*a[0][i+j]**3*a[t][i+j] for x in row] for i,row in enumerate(W)] for t in range(3)]
        den=lcm(*(x.denominator for mat in mats for row in mat for x in row))
        A,B,C=([[int(x*den) for x in row] for row in mat] for mat in mats)
        AA=mul(A,A)
        BA=mul(B,A)
        seq=[pair(AA,AA),pair(BA,AA),pair(mul(C,A),AA),pair(mul(B,B),AA),pair(BA,BA)]
        for i,x in enumerate(seq):totals[i]+=Q((2*j+1)*x,den**4)
    z=totals[0]
    m,t,p,q=[v/z for v in totals[1:]]
    # Relative error per face <= exp(2 beta) beta^(N+1)/(N+1)! with e<3.
    import math
    d=Q(3**(2*beta)*beta**(N+1),math.factorial(N+1))
    e=2*((1+d)**20-1)/(1-d)**20
    vals=[]
    for s in [1,-1]:
        top=p+s*q-(1+s)*m*m
        bot=t+s*p-(1+s)*m*m
        assert bot>6*e and top>6*e
        lo=(top-6*e)/(bot+6*e)
        hi=(top+6*e)/(bot-6*e)
        vals.append([int(lo*10**9),math.ceil(hi*10**9)])
    return dict(beta=beta,degree=N,mean=float(m),second=float(t),adjacent=float(p-m*m),opposite=float(q-m*m),channels_in_billionths=vals)
if __name__=='__main__':print(run())
