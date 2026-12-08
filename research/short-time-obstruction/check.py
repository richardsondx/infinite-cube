from fractions import Fraction as F
from decimal import Decimal as D, localcontext

def inverse(a):
    N=len(a)
    rows=[list(row)+[F(i==j) for j in range(N)] for i,row in enumerate(a)]
    for j in range(N):
        k=next(i for i in range(j,N) if rows[i][j])
        rows[k],rows[j]=rows[j],rows[k]
        z=rows[j][j]; rows[j]=[v/z for v in rows[j]]
        for i in range(N):
            if i!=j:
                z=rows[i][j];rows[i]=[a-z*b for a,b in zip(rows[i],rows[j])]
    return [r[N:] for r in rows]

def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))

def run(N):
    r=[F(j+1,N+2) for j in range(N+1)]
    V=[[x**i for x in r] for i in range(N+1)]
    Vinv=inverse(V)
    bound=max(sum(map(abs,row)) for row in Vinv)
    p=4
    while True:
        a=F(1,2**p);d=F(1,(p+1)**3)
        if bound*N*a < d/(2*(N+1)): break
        p+=1
    worst=D(0)
    for k2 in [F(0), F(1,64),F(1,4),F(1),F(4)]:
        pair=[1/(1+a*k2),1/(1+a*(k2+1))]
        diff=[(1-d)*(pair[0]**n-pair[1]**n) for n in range(N+1)]
        u=[d/(N+1)]*(N+1)
        w=[q+dot(row,diff) for q,row in zip(u,Vinv)]
        assert all(v>d/(2*(N+1)) for v in w)
        assert sum(w)==d
        for n,row in enumerate(V):
            assert (1-d)*pair[0]**n+dot(row,u)==(1-d)*pair[1]**n+dot(row,w)
        assert (1-d)*pair[0]+dot(V[1],u) <= 1-d*(1-r[-1])
        with localcontext() as c:
            c.prec=95
            dec=lambda x:D(x.numerator)/D(x.denominator)
            n=2**p
            c0=(1-dec(d))*c.power(dec(pair[0]),D(n))
            cm=(1-dec(d))*c.power(dec(pair[1]),D(n))
            # Sum of positive high branches below this cutoff can be
            # omitted with absolute error at most 1e-40.
            assert c.power(dec(r[-1]),D(n)) < D('1e-40')
            worst=max(worst,abs(c0-(-dec(k2)).exp()),abs(cm-(-dec(k2)-1).exp()))
    print(f"N={N:2}, step=2^-{p}: all five exact moment profiles passed; time-one limit maximum error {worst:.3E}")

if __name__=='__main__':
    for n in [1,2,4,8,12]: run(n)
