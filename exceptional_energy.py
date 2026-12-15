"""Compare square-weighted event mass with energy from paired conditional replicas."""
import numpy as np
from scipy.linalg import eigh


def forms(features, probability, replicas, rates):
    """Equally weighted rows. Replicas have shape (rows, updates, 2, features)."""
    if any(np.iscomplexobj(a) for a in (features, probability, replicas, rates)):
        raise ValueError('real inputs required')
    x, p, y, r = (np.asarray(a, dtype=float) for a in
                  (features, probability, replicas, rates))
    if x.ndim != 2 or len(x) < 2 or x.shape[1] < 1:
        raise ValueError('features must have shape (n,d), n>=2, d>=1')
    n, d = x.shape
    if p.shape != (n,) or r.ndim != 1 or not len(r) or y.shape != (n,len(r),2,d):
        raise ValueError('inconsistent probability, rates or replica shape')
    if not all(np.isfinite(a).all() for a in (x,p,y,r)):
        raise ValueError('nonfinite input')
    if np.any((p<0)|(p>1)) or np.any(r<=0):
        raise ValueError('invalid probabilities or rates')
    z = x-x.mean(axis=0)
    diff = y[:,:,0]-y[:,:,1]
    energy = np.einsum('nui,nuj,u->ij',diff,diff,r)/(2*n)
    return z.T@z/n, z.T@(p[:,None]*z)/n, energy


def compare(g, q, energy, delta):
    """Minimum nonnegative K for Q <= delta G + K energy on the supplied span."""
    if not 0 <= delta < 1:
        raise ValueError('delta must be in [0,1)')
    for a in (g,q,energy):
        if (a.ndim!=2 or not a.size or a.shape!=g.shape or a.shape[0]!=a.shape[1]
                or not np.isfinite(a).all() or not np.allclose(a,a.T)):
            raise ValueError('expected matching real symmetric matrices')
    for a in (g,energy):
        s = np.linalg.eigvalsh(a)
        if s[0] <= 1e-10*s[-1]:
            raise ValueError('singular or ill-conditioned covariance or energy')
    spectrum = eigh(q,g,eigvals_only=True)
    if spectrum[0]<-1e-8 or spectrum[-1]>1+1e-8:
        raise ValueError('event form outside covariance range')
    vals, vec = eigh(q-delta*g,energy)
    c = vec[:,-1]
    c = c/c[np.argmax(abs(c))]
    return dict(delta=delta, min_K=max(0.,float(vals[-1])),
                worst_square_mass=float(spectrum[-1]), coefficients=c.tolist(),
                mode_mass=float(c@q@c/(c@g@c)), mode_energy=float(c@energy@c/(c@g@c)))


def add_arguments(p):
    p.add_argument('input',help='NPZ with features, probability, replicas, rates')
    p.add_argument('--delta',type=float,default=.1)


def run_from_args(args):
    data = np.load(args.input,allow_pickle=False)
    if not isinstance(data,np.lib.npyio.NpzFile):
        raise ValueError('NPZ required')
    with data:
        keys = ('features','probability','replicas','rates')
        if not set(keys)<=set(data.files):
            raise ValueError('missing arrays')
        g,q,d = forms(*(data[k] for k in keys))
    return dict(scope='empirical matrices only; conditional sampling and update rates assumed',
                **compare(g,q,d,args.delta))
