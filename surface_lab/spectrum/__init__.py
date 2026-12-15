from fractions import Fraction as Q
import math


def coeff(d,b):
    x=Q(b,2)
    term=x**(d-1)/math.factorial(d)
    total=term
    for j in range(1,42):
        term*=x*x/(j*(d+j))
        total+=term
    r=x*x/(42*(d+42))
    return total,total+term*r/(1-r)

def su2(b):
    if type(b) is not int or not 1 <= b <= 6:
        raise ValueError("Use integer beta from 1 to 6")
    D=18
    sums=[[Q(0),Q(0)] for _ in range(3)]
    rows=[]
    for d in range(1,D+1):
        lo,hi=coeff(d,b)
        nl,nh=coeff(d+1,b)
        rates=[Q(d-1,b)+nl/hi,Q(d-1,b)+nh/lo]
        for j in range(3):
            for k,a in enumerate((lo,hi)):
                sums[j][k]+=d*d*a**6*rates[k]**j
        rows.append([d,float(d*d*lo**6),float(rates[0])])
    # d>D: a_d <= x^(d-1)/d! / (1-x²/(d+1)); score <= d+3.
    d=D+1
    x=Q(b,2)
    u=x**(d-1)/math.factorial(d)/(1-x*x/(d+1))
    r=Q(d+1,d)**4*(x/(d+1))**6
    assert r<1
    for j in range(3):sums[j][1]+=d*d*u**6*(d+3)**j/(1-r)
    z,m,h=sums
    l=h[0]/z[1]-(m[1]/z[0])**2
    u=h[1]/z[0]-(m[0]/z[1])**2
    assert 0<l<=u and u-l<Q(1,10**16)
    scale=10**15
    interval=[int(l*scale),math.ceil(u*scale)]
    mu=float(m[0]/z[0])
    for row in rows:
        row[1]/=float(z[0])
        row.append(row[1]*(row[2]-mu)**2)
    assert abs(sum(r[3] for r in rows)-float(l))<1e-14
    return dict(b=b,cov=float(l),interval=interval,modes=rows[:9])
