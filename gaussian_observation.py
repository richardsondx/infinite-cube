"""Continuous upper-barrier Gaussian observation of a supplied finite prior."""
import numpy as np
from scipy.special import ndtr, log_ndtr, roots_legendre


def crossing(x, t, barrier):
    """P(max_{s<=t} (s*x + Brownian_s) >= barrier) by reflection."""
    x = np.asarray(x, dtype=float)
    if not (np.isfinite(x).all() and np.isfinite([t,barrier]).all() and t>0 and barrier>0):
        raise ValueError("finite signal, positive time and positive barrier required")
    root = np.sqrt(t)
    with np.errstate(over='raise',invalid='raise'):
        try:
            p = ndtr(root*x-barrier/root)
            p += np.exp(2*barrier*x + log_ndtr(-root*x-barrier/root))
        except FloatingPointError as exc:
            raise ValueError("rescale signal or time") from exc
    if not np.all(np.isfinite(p)) or np.max(p)>1+1e-9:
        raise ValueError("unstable crossing probability")
    return np.minimum(p,1.)


def audit(signal, features, t, barrier, weights=None, order=96):
    """Whiten centered features and integrate surviving posterior variance."""
    x = np.asarray(signal,dtype=float)
    f = np.asarray(features,dtype=float)
    if x.ndim!=1 or len(x)<2 or f.ndim!=2 or f.shape[0]!=len(x) or not f.shape[1]:
        raise ValueError("supply signal (n,) and features (n,d), n>=2 and d>=1")
    w = np.ones_like(x) if weights is None else np.asarray(weights,dtype=float)
    if w.shape!=x.shape or not np.isfinite(w).all() or np.any(w<=0) or not np.isfinite(f).all():
        raise ValueError("need finite features and positive finite weights")
    if not isinstance(order,int) or not 16<=order<=512:
        raise ValueError("quadrature order must be 16..512")
    hit = crossing(x,t,barrier)
    w = w/w.max()
    w = w/w.sum()
    f = f-w@f
    gram = f.T@(w[:,None]*f)
    eig,u = np.linalg.eigh(gram)
    if eig[0]<=1e-10*eig[-1]:
        raise ValueError("centered feature span is singular or ill-conditioned")
    whiten = u/np.sqrt(eig)
    z = f@whiten
    bad = z.T@((w*hit)[:,None]*z)
    prob = float(w@hit)
    vals,vec = np.linalg.eigh(bad)
    # y is the endpoint in units of sqrt(t). Conditional on y the bridge
    # survival factor is independent of the drift, so posterior weights
    # come from the ordinary Gaussian likelihood.
    mu = x*np.sqrt(t)
    a = barrier/np.sqrt(t)
    low, high = float(mu.min()-10), min(a,float(mu.max()+10))
    if not 0<high-low<=80:
        raise ValueError("rescale the observation to resolve the surviving density")

    def integrate(n):
        knots,q = roots_legendre(n)
        y = low+(knots+1)*(high-low)/2
        q *= (high-low)/2*(-np.expm1(-2*a*(a-y)))/np.sqrt(2*np.pi)
        # Subtract unnormalized posterior mean squares from exact surviving
        # second moments. Avoid constructing n x samples x features arrays.
        lost = np.zeros_like(gram)
        mass = 0.
        for j in range(0,n,16):
            density = np.exp(-.5*(y[j:j+16,None]-mu)**2)*w
            p = density.sum(axis=1)
            means = density@z
            scale = q[j:j+16]
            mass += scale@p
            norm = np.sqrt(np.where(p>0,p,1))
            m = means/norm[:,None]
            lost += m.T@(scale[:,None]*m)
        return np.eye(len(gram))-bad-lost, abs(mass-(1-prob))

    good,err = integrate(order)
    coarse,_ = integrate(order//2)
    delta = float(np.linalg.norm(good-coarse,2))
    if err>1e-7 or delta>1e-5 or not np.isfinite([err,delta]).all():
        raise ValueError("unresolved integral; increase --order or rescale signal")
    retained,directions = np.linalg.eigh(good)
    if retained[0]<-1e-7 or retained[-1]>1+1e-7:
        raise ValueError("inconsistent posterior variance")
    def direction(v):
        c = whiten@v
        return (c/c[np.argmax(abs(c))]).tolist()
    return dict(time=t,barrier=barrier,ordinary_hit=prob,worst_square_hit=float(vals[-1]),
                worst_hit_coefficients=direction(vec[:,-1]),
                min_retained=float(retained[0]),min_retained_coefficients=direction(directions[:,0]),
                retained_spectrum=retained.tolist(),mass_error=float(err),order_change=delta)


def add_arguments(p):
    p.add_argument("input",help="NPZ containing real signal, features and optional weights")
    p.add_argument("--time",type=float,default=1.)
    p.add_argument("--barrier",type=float,default=3.)
    p.add_argument("--order",type=int,default=96)


def run_from_args(args):
    data = np.load(args.input,allow_pickle=False)
    if not isinstance(data,np.lib.npyio.NpzFile):
        raise ValueError("NPZ required")
    with data:
        if not {'signal','features'}<=set(data.files):
            raise ValueError("missing signal or features")
        arrays = {k:data[k] for k in ('signal','features','weights') if k in data}
        if any(v.dtype.kind not in 'iuf' for v in arrays.values()):
            raise ValueError("real numeric arrays required")
        return dict(scope="supplied finite prior and centered span only; numerical quadrature",
                    **audit(**arrays,t=args.time,barrier=args.barrier,order=args.order))
