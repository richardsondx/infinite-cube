from fractions import Fraction as F
from math import factorial

def purity(z1lo,z1hi,z2lo,z2hi):
    if not (0<z1lo<=z1hi and 0<=z2lo<=z2hi):
        raise ValueError("ordered common-law partition-function intervals required")
    p=z2lo/z1hi**2
    if p>1:
        raise ValueError("inconsistent partition-function intervals")
    return p

def verify_ratio(p,r):
    """Strict claim lambda1/lambda0 < r, from a lower bound on purity."""
    if not 0<r<1: raise ValueError("ratio threshold outside (0,1)")
    return p>(1+r*r)/(1+r)**2

def bessel(n,b,m=36):
    b=F(b); x=b/2
    t=x**n/factorial(n); s=t
    for j in range(m):
        t*=x*x/((j+1)*(n+j+1)); s+=t
    q=x*x/((m+1)*(n+m+1))
    if q>=1: raise ValueError("increase number of Bessel terms")
    return s,s+t*q/(1-q)

def exp_bound(x,m=52):
    x=F(x)
    if x<0: raise ValueError("positive argument expected")
    s=t=F(1)
    for j in range(m):
        t*=x/(j+1); s+=t
    q=x/(m+1)
    if q>=1: raise ValueError("increase number of exponential terms")
    return s,s+t*q/(1-q)

def theta_bound(bs,bt,cut=10,steps=1,trial=True):
    """Actual connected two-square SU(2) theta graph, all gauge invariants.
    Static partition bounds from electric comparison, not a continuum input.
    """
    bs,bt=F(bs),F(bt)
    if not (0<bs<=6 and 0<bt<=6 and cut>=1 and steps>=1):
        raise ValueError("checked geometry/coupling range only")
    v,vhi=bessel(1,bt)
    # Trial vacuum lower bound: the two independent plaquette variables after tree gauge.
    z=2*bessel(1,bs)[0]/bs
    L=z*z/exp_bound(2*bs)[1]
    if trial:
        # Nonnegative coefficients allow entrywise lower enclosures.
        # Chars: 1, chi(P)+chi(Q), chi(PQ). Electric modes: 1, r1^4, r1^6.
        t=bessel(2,bt)[0]/vhi
        vsp=bessel(1,bs)[1]
        m=2*bessel(2,bs)[0]/vsp
        ell=3*bessel(3,bs)[0]/vsp
        a,b=t*t,t*t*t
        g=((F(1),2*a*m,b*m*m/2),
           (2*a*m,a*a*(2*(1+ell)+2*m*m),a*b*(1+ell)*m),
           (b*m*m/2,a*b*(1+ell)*m,b*b*(1+ell*ell/3)))
        # Float only proposes rational coefficients, never certifies them.
        gf=[[float(y) for y in x] for x in g]
        def ray(x,y):
            return (1+2*(gf[0][1]*x+gf[0][2]*y)+gf[1][1]*x*x+2*gf[1][2]*x*y+gf[2][2]*y*y)/(1+2*x*x+y*y)
        _,i,j=max((ray(i/40,j/40),i,j) for i in range(41) for j in range(41))
        c,d=F(i,40),F(j,40)
        L*= (1+2*(g[0][1]*c+g[0][2]*d)+g[1][1]*c*c+2*g[1][2]*c*d+g[2][2]*d*d)/(1+2*c*c+d*d)
    r=[F(1)]+[min(F(1),bessel(j+1,bt)[1]/v) for j in range(1,cut+2)]
    # Nontrivial theta spin networks have at least two nonzero paths.
    rfirst=(r[1]**4/L)**steps
    if rfirst>=1: return {"vacuum_lower":L,"ratio_upper":None,"p_lower":None}
    # Crude but certified sum over admissible triples inside cut.
    finite=F(0)
    for i in range(cut+1):
        for j in range(cut+1):
            for k in range(abs(i-j),min(cut,i+j)+1,2):
                if i or j or k: finite+=(r[i]*r[j]**3*r[k]**3)**steps
    # For n>cut bound r_n <= r_(cut+1) q^(n-cut-1) using I_(v+1)/I_v <= b/(2(v+1)).
    q=bt/(2*(cut+3))
    tails=[r[-1]**ell/(1-q**ell) for ell in (steps,3*steps,3*steps)]
    parts=[sum(x**ell for x in r[:-1]) for ell in (steps,3*steps,3*steps)]
    upper=finite + tails[0]*(parts[1]+tails[1])*(parts[2]+tails[2]) + parts[0]*tails[1]*(parts[2]+tails[2]) + parts[0]*parts[1]*tails[2]
    # At least the vacuum contributes to Z(2n). First bound on Z(n)-lambda0^n.
    p=1/(1+upper/L**steps)**2
    return {"vacuum_lower":L,"ratio_upper":rfirst,"p_lower":p}

def matched_intervals(a,b):
    """Only records from one law/normalization/geometry and periods n,2n may be joined."""
    keys=("action_hash","mesh","box","group","physical_sector","normalization")
    if any(k not in a or k not in b or a[k]!=b[k] for k in keys):
        raise ValueError("physical trace provenance mismatch")
    if "steps" not in a or "steps" not in b or a["steps"]<=0 or b["steps"]!=2*a["steps"]:
        raise ValueError("second period must be exactly twice the first")
    return purity(a["lo"],a["hi"],b["lo"],b["hi"])

def bridge_lower(dhi):
    """Mean squared Hellinger distance bound, H²=1-affinity."""
    if not 0<=dhi<=1: raise ValueError("mean deficit must be within [0,1]")
    return (1-dhi)**2

def interpolation(p0lo, spans):
    """Propagate a purity lower bound via certified derivative intervals.
    spans: contiguous (start, end, loDerivative, hiDerivative) rows for log P.
    A crude exact lower exp bound on negative changes prevents optimism.
    """
    if not 0<p0lo<=1: raise ValueError("bad anchor")
    stop=None; diff=F(0)
    for a,b,lo,hi in spans:
        if b<=a or lo>hi or (stop is not None and a!=stop):
            raise ValueError("unmatched/invalid contiguous derivative cover")
        diff+=(b-a)*lo
        stop=b
    if diff<0: return p0lo/exp_bound(-diff)[1]
    answer=p0lo*exp_bound(diff)[0]
    if answer>1: raise ValueError("inconsistent purity anchor/derivative certificates")
    return answer
