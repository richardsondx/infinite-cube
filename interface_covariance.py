"""Periodic SU(2) interface covariance with translated partitions and held-out modes."""
import subprocess
import numpy as np


def transform(fields):
    return np.fft.fftn(fields, axes=(-4,-3,-2), norm='ortho')


def outer(x):
    return x[..., :,None] * x[...,None,:].conj()


def sample(exe, n, beta, seed, count, burn, depth, hot):
    """One chain. Keep only sufficient statistics per wave vector."""
    args = [exe, n, beta, seed, count, burn, depth, int(hot)]
    size = 33*n**3*3*4
    g = d = mean = 0
    with subprocess.Popen(list(map(str,args)), stdout=subprocess.PIPE) as proc:
        for _ in range(count):
            buf = proc.stdout.read(size)
            if len(buf) != size:
                raise ValueError("incomplete sampler output")
            x = np.frombuffer(buf, dtype=np.float32).reshape(33,n,n,n,3)
            y = transform(x.astype(float))
            g = g + outer(y[0])
            mean = mean + y[0,0,0,0].real
            h = y[1:].reshape(16,2,n,n,n,3)
            d = d + np.einsum('bt...i,bt...j->t...ij',h,h.conj())/2
        if proc.wait():
            raise ValueError("sampler failed")
    return g/count, d/count, mean/count


def pool(chains):
    if not chains:
        raise ValueError("empty chain set")
    g, d, m = [np.mean(parts, axis=0) for parts in zip(*chains)]
    # Only zero momentum survives averaging over translations.
    g[0,0,0] -= outer(m)
    return g, d


def minimum(g, d):
    """Whiten all orientation triples. Never silently discard a null direction."""
    if g.shape != d.shape or g.ndim != 5 or g.shape[-2:] != (3,3):
        raise ValueError("expected matching 3D grids of 3x3 forms")
    for a in (g,d):
        if not np.isfinite(a).all() or not np.allclose(a,a.conj().swapaxes(-1,-2)):
            raise ValueError("invalid Hermitian form")
    vals, u = np.linalg.eigh(g)
    if vals.min() <= 1e-10*vals.max():
        raise ValueError("singular or ill-conditioned covariance")
    w = u / np.sqrt(vals[...,None,:])
    e, v = np.linalg.eigh(w.conj().swapaxes(-1,-2) @ d @ w)
    if e.min() < -1e-9:
        raise ValueError("negative replica energy")
    k = tuple(map(int,np.unravel_index(np.argmin(e[...,0]), e.shape[:-1])))
    a = w[k] @ v[k][:,0]
    a = a / a[np.argmax(abs(a))]
    return k, a, float(e.min())


def ratios(chains, k, a):
    g, d = pool(chains)
    denom = (a.conj() @ g[k] @ a).real
    if not np.isfinite(denom) or denom <= 0:
        raise ValueError("no validation variance")
    r = (a.conj() @ d[(slice(None),)+k] @ a).real / denom
    if not np.isfinite(r).all():
        raise ValueError("invalid validation score")
    return r


def evaluate(chains, k, a):
    if len(chains)<2:
        raise ValueError("need independent validation chains")
    r = ratios(chains,k,a)
    leave = [ratios(chains[:i]+chains[i+1:],k,a) for i in range(len(chains))]
    se = np.std(leave, axis=0)*np.sqrt(len(chains)-1)
    return dict(momentum=list(k), orientation=[[z.real,z.imag] for z in map(complex,a)],
                estimates=r.tolist(), chain_jackknife_se=se.tolist())


def report(chains):
    if len(chains)<4 or len(chains)%2:
        raise ValueError("use equal training and validation groups of at least two chains")
    split = len(chains)//2
    g,d = pool(chains[:split])
    k,a,score = minimum(g,d[-1])
    test = chains[split:]
    return dict(scope="finite periodic translated partitions, sampling only",
                dimension=int(np.prod(g.shape[:-1])), training_min=score,
                mode=evaluate(test,k,a),
                uniform=evaluate(test,(0,0,0),np.ones(3)))


def add_arguments(p):
    p.add_argument('--side',type=int,default=4)
    p.add_argument('--beta',type=float,default=0.)
    p.add_argument('--seed',type=int,default=37)
    p.add_argument('--chains',type=int,default=4)
    p.add_argument('--count',type=int,default=32)
    p.add_argument('--burn',type=int,default=20)
    p.add_argument('--depth',type=int,default=4)


def run_from_args(args):
    from pathlib import Path
    import tempfile
    n = args.side
    if n%2 or not 4<=n<=16 or not 0<=args.beta<=100:
        raise ValueError("even side 4..16 and beta 0..100 required")
    if not 4<=args.chains<=32 or args.chains%2 or args.count<4 or args.burn<0 or args.depth<2:
        raise ValueError("even chains 4..32, count >=4, burn >=0 and depth >=2 required")
    if not 0<=args.seed<=2**64-args.chains or max(args.count,args.burn,args.depth)>10**6:
        raise ValueError("seed or sweep count out of range")
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/'wall'
        src = Path(__file__).with_name('interface_sampler.cc')
        if subprocess.run(['c++','-std=c++17','-O3',str(src),'-o',str(exe)]).returncode:
            raise ValueError('C++17 compiler required')
        data = [sample(exe,n,args.beta,args.seed+i,args.count,args.burn,args.depth,i%2)
                for i in range(args.chains)]
    return dict(settings=vars(args), depths=[1,args.depth], **report(data))
