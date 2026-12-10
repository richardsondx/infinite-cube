import itertools, math
import numpy as np

def boundary(n,d,k):
    def cells(j):
        for mask in itertools.combinations(range(d),j):
            yield from ((mask,x) for x in itertools.product(*(range(n if i in mask else n+1) for i in range(d))))
    cols=list(cells(k)); rows={c:i for i,c in enumerate(cells(k-1))}
    A=np.zeros((len(rows),len(cols)),dtype=int)
    for j,(m,x) in enumerate(cols):
        for p,i in enumerate(m):
            m1=m[:p]+m[p+1:]; xx=list(x); xx[i]+=1
            A[rows[m1,tuple(xx)],j]+=(-1)**p
            A[rows[m1,x],j]-=(-1)**p
    return A

def gap(s): return 4*math.asinh(math.sqrt(s)/2)
for d in (2,3):
    for n in range(1,6):
        b1,b2=boundary(n,d,1),boundary(n,d,2)
        assert not np.any(b1@b2)
        # Positive curl spectrum checked against the full tensor formula, with multiplicities
        actual=np.linalg.svd(b2,compute_uv=False)**2
        actual=sorted(actual[actual>1e-9])
        expect=[]
        for ks in itertools.product(range(n+1),repeat=d):
            m=sum(k>0 for k in ks)
            if m>=2:
                expect += [sum(4*math.sin(math.pi*k/(2*(n+1)))**2 for k in ks)]*(m-1)
        assert len(actual)==len(expect)==b1.shape[1]-b1.shape[0]+1
        assert np.allclose(actual,sorted(expect),atol=1e-11,rtol=0)
s=8*math.sin(math.pi/4)**2
assert abs(math.exp(-gap(s))-(17-12*math.sqrt(2)))<1e-14
assert abs(math.exp(-gap(3))-((5-math.sqrt(21))/2)**2)<1e-14
print("10 full-spectrum incidence controls (2D/3D, widths 1–5); two exact-form calibrations")
print("N    normalized second eigenvalue  N*lattice gap")
for n in (1,2,4,8,16,64,256,1024):
    g=gap(8*math.sin(math.pi/(2*(n+1)))**2)
    print(f"{n:<4} {math.exp(-g):.9f}                     {n*g:.9f}")

def pooled(n,R,tau):
    # Exact Gaussian mode formula, evaluated with floating-point arithmetic.
    k=np.indices((n+1,)*3)
    mult=np.maximum(np.count_nonzero(k,axis=0)-1,0)
    s=np.sum(4*np.sin(np.pi*k/(2*(n+1)))**2,axis=0)
    gg=4*np.arcsinh(np.sqrt(s)/2)
    w=1.5*mult*s/(s+4)
    soft=(np.count_nonzero(k,axis=0)==2)&(np.sum(k*k,axis=0)==2)
    a=R/n; z=w*np.exp(-2*math.floor(tau/a)*gg)
    return w[soft].sum()/w.sum(), z[soft].sum()/z.sum(), z.sum()/a**2
print("Gaussian pooled-action calibration (side=2; prep time=0.5)")
data=[]
for n in (8,16,32,64,96):
    v=pooled(n,2,0.5); data.append(v)
    print(n, *(f"{x:.9g}" for x in v))
assert data[-1][0]<data[0][0]/1e4
assert data[-1][1]>0.1
assert 0.5 < data[-1][2]/data[-2][2] < 2

# Adversarial mark calibration: opposite sign loses 2 powers of s in weight.
for n in (8,16,32,64,128,256):
    s=8*math.sin(math.pi/(2*(n+1)))**2
    r=math.exp(-gap(s)/2)
    c=math.sqrt(s+s*s/4)
    # Independent finite difference for the ground-curvature derivative.
    eps=1e-5
    opp=lambda t: math.sqrt(s+s*s*math.exp(-2*t)/4)
    deriv=(math.log(opp(eps))-math.log(opp(-eps)))/(2*eps)
    assert abs(deriv+s/(s+4))<1e-9
    same=3/8*(1-r*r)**2
    diff=same*(s/(s+4))**2
    if n in (8,256): print("same/opposite Gaussian mark",n,same,diff,diff/same)
