"""Exact arithmetic on supplied certificates. No simulation or remote execution."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256


def require(b):
    if not b:
        raise ValueError("input outside certificate domain or evidence changed")


def q(v):
    require(type(v) in (str, int))
    return Q(v)


def nat(n):
    require(type(n) is int and n > 0)
    return n


def matrix(rows, size=None):
    require(type(rows) is list and rows and
            all(type(r) is list and len(r)==len(rows) for r in rows))
    require(size is None or len(rows)==size)
    a = [[q(x) for x in r] for r in rows]
    require(a == list(map(list,zip(*a))))
    return a


def diff(t,g,a):
    return [[t*x-y for x,y in zip(r,s)] for r,s in zip(g,a)]


def form(a,v):
    return sum(x*y*z for x,r in zip(v,a) for y,z in zip(v,r))


def inertia(a):
    """Negative count, nullity and one negative vector by congruence."""
    n = len(a)
    if not n:
        return 0,0,None
    i = next((k for k in range(n) if a[k][k]),None)
    if i is None:
        pair = next(((j,k) for j,r in enumerate(a) for k,x in enumerate(r) if x),None)
        if pair is None:
            return 0,n,None
        i,j = pair
        # Replace e_i by e_i + e_j to obtain a nonzero pivot.
        b = [row[:] for row in a]
        for k in range(n):
            b[i][k] += b[j][k]
        for k in range(n):
            b[k][i] += b[k][j]
        count,null,v = inertia(b)
        if v:
            v[j] += v[i]
        return count,null,v
    p = a[i][i]
    rest = [j for j in range(n) if j!=i]
    b = [[a[j][k]-a[j][i]*a[i][k]/p for k in rest] for j in rest]
    count,null,v = inertia(b)
    if p<0:
        v = [Q(j==i) for j in range(n)]
    elif v:
        v.insert(i,-sum(x*a[i][j] for x,j in zip(v,rest))/p)
    return count+(p<0),null,v


def psd(a):
    require(inertia(a)[0]==0)


def transfer(gram,retained,error,tail,bits):
    g = matrix(gram)
    n = len(g)
    require(n>=2 and inertia(g)[:2]==(0,0) and nat(bits)<=256)
    a = matrix(retained,n)
    psd(a)
    e,t = q(error),q(tail)
    require(min(e,t)>=0)
    hi = Q(1)
    while inertia(diff(hi,g,a))[0]:
        hi *= 2
    def bound(k):
        l,r = Q(0),hi
        for _ in range(bits):
            m = (l+r)/2
            if inertia(diff(m,g,a))[0]>=k:
                l = m
            else:
                r = m
        return max(Q(0),l-e),r+e+t
    x,y = bound(1),bound(2)
    ratio = [y[0]/x[1],min(Q(1),y[1]/x[0])] if x[0]>0 else None
    return dict(top=x,second=y,ratio=ratio,tail_ceiling_exclusive=x[0]-y[1]+t,
                scope="one positive finite-rank approximation plus ordered tail")


def complement(gram,retained,coupling2,omitted,target,*,price=True):
    g = matrix(gram)
    a,b = [matrix(x,len(g)) for x in (retained,coupling2)]
    psd(g)
    psd(b)
    c,t = q(omitted),q(target)
    require(0<=c<t<1)
    margin = diff(t,g,a)
    cost = diff(t-c,margin,b)
    _,_,v = inertia(cost)
    psd(a)
    # How large could the omitted diagonal be at the same target?
    ceiling = None
    if price and not inertia(diff(t,margin,b))[0]:
        lo,hi = Q(0),t
        for _ in range(32):
            m = (lo+hi)/2
            if inertia(diff(t-m,margin,b))[0]:
                hi = m
            else:
                lo = m
        ceiling = [lo,hi]
    result = dict(omitted_ceiling=ceiling,covered=v is None, direction=v,
                  scope="sufficient bound on supplied vacuum-free block only")
    if v:
        result.update(available=form(margin,v)*(t-c),charged=form(b,v))
    return result


def leakage(gram,first,second,target,omitted=None,trace2=None):
    """Recover leakage exactly from moments at 0, h, 2h on independent words."""
    g = matrix(gram)
    n = len(g)
    require(inertia(g)[:2]==(0,0))
    a,h = [matrix(r,n) for r in (first,second)]
    psd(diff(1,a,h))
    psd(diff(1,g,a))
    rows = [r+s+w for r,s,w in zip(g,a,h)]
    for j in range(n):
        pivot = rows[j][j]
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(n):
            if i!=j:
                factor = rows[i][j]
                rows[i] = [x-factor*y for x,y in zip(rows[i],rows[j])]
    b = [[str(h[i][j]-sum(a[i][k]*rows[k][n+j] for k in range(n)))
          for j in range(n)] for i in range(n)]
    require((omitted is None)!=(trace2 is None))
    extra = {}
    if trace2 is not None:
        from math import isqrt
        aa = sum(rows[i][n+j]*rows[j][n+i] for i in range(n) for j in range(n))
        hh = sum(rows[i][2*n+i] for i in range(n))
        spent = 2*hh-aa
        remainder = q(trace2)-spent
        require(remainder>=0)
        scale = 2**48
        squared = remainder*scale**2
        k = isqrt(squared.numerator//squared.denominator)
        c = Q(k+int(k*k<squared),scale)
        extra = dict(spent=spent,omitted_upper=c)
        omitted = str(c)
        if c>=q(target):
            # The supplied trace cannot pay for the strict Schur denominator.
            psd(matrix(b))
            psd(a)
            require(0<q(target)<1)
            return dict(covered=False,coupling2=b,**extra,
                        scope="trace allowance too large for this test")
    result = complement(gram,first,b,omitted,target)
    result.update(coupling2=b,**extra)
    return result


def soft(moments,target,radius=0):
    t = q(target)
    eps = q(radius)
    require(eps>=0 and 0<t<1 and len(moments)>=2 and len(moments)%2==0)
    n = len(moments[0])
    a = [matrix(m,n) for m in moments]
    def block(k):
        return [[a[i//n+j//n+k][i%n][j%n] for j in range(size)] for i in range(size)]
    size = len(a)//2*n
    g,h = block(0),block(1)
    psd(h)
    psd(diff(1,g,h))
    _,_,v = inertia(diff(t,g,h))
    # Each perturbation entry is at most (1+t)*eps. The row sum bounds
    # its operator norm. Count the strictly negative subspace after charging it.
    robust = diff(t,g,h)
    for i in range(size):
        robust[i][i] += size*(1+t)*eps
    count = inertia(robust)[0]
    result = dict(rank_above_target_lower=count,
                  excluded_for_supplied_measure=count>0,coefficients=v,
                  scope="one proposed upper transfer edge, vacuum-removed moments with supplied error")
    if v:
        mass = form(g,v)
        require(mass>0)
        penalty = (1+t)*eps*sum(map(abs,v))**2
        excess = form(h,v)-t*mass
        result.update(nominal_quotient=form(h,v)/mass,penalty=penalty,
                      radius_ceiling_exclusive=excess/((1+t)*sum(map(abs,v))**2),
                      rank_above_target_lower=max(count,int(excess>penalty)),
                      excluded_for_supplied_measure=count>0 or excess>penalty,
                      weight_above_target_lower=max(Q(0),(excess-penalty)/(1-t)))
    return result


def signed(total,deleted,error):
    def bounds(pair):
        require(type(pair) is list and len(pair)==2)
        l,r = map(q,pair)
        require(l<=r)
        return l,r
    l,r = bounds(total)
    a,b = bounds(deleted)
    e = q(error)
    require(e>=0)
    return dict(surviving=[l-b-e,r-a+e],scope="same signed reading without renormalizing")


def loss(A,T,d,correlations):
    from math import isqrt
    a,t,d = map(q,(A,T,d))
    require(min(a,t,d)>0)
    x = a*a*t/d**2
    k = isqrt(x.numerator//x.denominator)
    k += k*k<x
    require(type(correlations) is list and len(correlations)==k and
            all(type(row) is list and len(row)==2 for row in correlations))
    c = [tuple(map(q,row)) for row in correlations]
    require(all(l<=r for l,r in c) and c[0][0]>0)
    if all(l==r for l,r in c):
        psd([[c[abs(i-j)][0] for i in range(k)] for j in range(k)])
    def numerator(j):
        return 2*sum((k-i)*c[i][j] for i in range(1,k))
    vals = [Q(k-1,k)-numerator(j)/(k*k*z) for z in c[0] for j in (0,1)]
    l,r = max(Q(0),min(vals)),min(Q(1),max(vals))
    require(l<=r)
    return dict(K=k,loss=[l,r],scope="one physical time conditional on valid translated pairs")


def circle(terms,bits):
    # SU(2) circle, m=1. Bound each I_k(1) by a geometric tail.
    require(nat(terms)<=100)
    from math import factorial
    def bessel(k):
        term = Q(1,2**k*factorial(k))
        total = Q(0)
        for j in range(1,terms+1):
            total += term
            term /= 4*j*(j+k)
        return total,total+term/(1-Q(1,4*(terms+1)*(terms+1+k)))
    l,u = bessel(1)
    retained = [[0]*3 for _ in range(3)]
    retained[0][0] = 1
    err = Q(0)
    for i in (1,2):
        a,b = bessel(i+1)
        retained[i][i] = str(a/u)
        err = max(err,b/l-a/u)
    tail = bessel(4)[1]/l
    result = transfer([[int(i==j) for i in range(3)] for j in range(3)],
                      retained,str(err),str(tail),bits)
    result.update(scope="2D SU(2) circle m=1 only",error=err,tail=tail)
    return result


kits = dict(leakage=leakage,circle=circle,transfer=transfer,complement=complement,soft=soft,signed=signed,loss=loss)
root = Path(__file__).resolve().parent


def unique(pairs):
    require(len(dict(pairs))==len(pairs))
    return dict(pairs)


def main():
    p = argparse.ArgumentParser(description="Transfer Lens | exact checks for finite transfer data")
    p.add_argument('kit',choices=kits)
    p.add_argument('action',nargs='?',default='show',choices='show doctor launch drive evidence cleanup'.split())
    p.add_argument('--input',type=Path)
    p.add_argument('--work',type=Path,default=Path('.transfer-lens'))
    a = p.parse_args()
    folder = root/a.kit
    scratch = a.work/a.kit
    marker,report = scratch/'manifest',scratch/'report.json'
    if a.action == 'cleanup':
        require(marker.read_text() == 'transfer-lens/'+a.kit and not scratch.is_symlink())
        report.unlink(missing_ok=True)
        marker.unlink()
        scratch.rmdir()
        return
    data = (a.input or folder/'example.json').read_bytes()
    files = [Path(__file__),root/'README.md']
    inputs = json.loads(data, object_pairs_hook=unique)
    require(type(inputs) is dict and 'price' not in inputs)
    result = kits[a.kit](**inputs)
    record = dict(kit=a.kit,sha256=sha256(data).hexdigest(),
                  sources={i.name:sha256(i.read_bytes()).hexdigest() for i in files},
                  result=result)
    output = json.dumps(record,sort_keys=True,default=str,ensure_ascii=False,indent=2)
    if a.action == 'show':
        print(output)
    elif a.action == 'launch':
        scratch.mkdir(parents=True,exist_ok=False)
        marker.write_text('transfer-lens/'+a.kit)
    elif a.action in ('drive','evidence'):
        require(marker.read_text() == 'transfer-lens/'+a.kit and not scratch.is_symlink())
        if a.action == 'drive':
            with report.open('x') as f:
                f.write(output)
        else:
            require(report.read_text()==output)
            print(output)
    else:
        print('inputs and sources readable')


if __name__ == '__main__':
    main()
