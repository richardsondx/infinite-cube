"""Time-layer event escape using paired checkerboard redraws of Wilson links."""
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.special import ndtr, log_ndtr


def event(z, threshold, window, rule, floor):
    """Return one event per periodic time origin."""
    if not 1 <= window <= z.shape[-1]:
        raise ValueError('window must fit the time axis')
    if rule == 'mean':
        score = sum(np.roll(z,-i,axis=-1) for i in range(window))/window
    elif rule == 'all':
        score = z.copy()
        for i in range(1,window):
            np.minimum(score,np.roll(z,-i,axis=-1),out=score)
    else:
        raise ValueError('unknown persistence rule')
    return (z >= threshold) & (score >= floor)


def measure(z, threshold, window, rule, floor):
    """Input axes: chains, parents, parent/redraw0/redraw1, Euclidean time."""
    if z.ndim!=4 or z.shape[2]!=3 or not np.isfinite(z).all():
        raise ValueError('expected finite array (chains, samples, 3, time)')
    if not np.isfinite([threshold,floor]).all():
        raise ValueError('invalid threshold')
    a = event(z,threshold,window,rule,floor)
    base = a[:,:,0]
    count = int(base.sum())
    counts = base.sum(axis=(1,2))
    result = dict(count=count,chain_counts=counts.tolist(),frequency=count/base.size)
    if not count:
        return dict(result,status='no parent hits')
    # Unilateral exit fractions. Both updates start at the same parent.
    out = (base[:,:,None] & ~a[:,:,1:]).sum(axis=(1,2,3))*.5
    rate = float(out.sum()/count)
    x = z[:,:,0][base]
    hit = ndtr(x-3)+np.exp(6*x+log_ndtr(-x-3))
    if not np.isfinite(hit).all() or np.any(hit>1+1e-9):
        raise ValueError('unstable crossing calculation')
    result.update(mean_hit_probability=float(hit.mean()),pivot_exit=rate,
                  half_exit_proxy=rate/2,status='empirical only')
    if len(counts)>=3 and np.all(counts<count):
        loo = (out.sum()-out)/(count-counts)
        result['pivot_chain_se'] = float(loo.std()*np.sqrt(len(loo)-1))
    return result


def calibrate(data):
    if data.ndim!=4 or len(data)<4 or len(data)%2 or data.shape[2]!=3:
        raise ValueError('need equal train/test groups with at least two chains each')
    train = data[:len(data)//2,:,0]
    m,s = float(train.mean()),float(train.std())
    if not np.isfinite([m,s]).all() or s<=0:
        raise ValueError('invalid calibration')
    return m,s,(data[len(data)//2:]-m)/s


def add_arguments(p):
    for key,value in dict(side=4,chains=4,count=64,burn=40,seed=71,window=2).items():
        p.add_argument('--'+key,type=int,default=value)
    p.add_argument('--beta',type=float,default=1.)
    p.add_argument('--threshold',type=float,default=1.)
    p.add_argument('--floor',type=float,default=0.)
    p.add_argument('--rule',choices=['mean','all'],default='mean')


def run_from_args(args):
    n = args.side
    if n%2 or not 4<=n<=24 or not 0<args.beta<=100 or not 1<=args.window<=n:
        raise ValueError('even side 4..24, positive beta <=100, window 1..side required')
    if args.chains%2 or not 4<=args.chains<=32 or not 0<=args.seed<=2**64-args.chains:
        raise ValueError('even chains 4..32 and valid base seed required')
    if not 0<=args.burn<=100000 or not 1<=args.count<=100000 or args.chains*args.count*n>4000000:
        raise ValueError('invalid or excessive sample size')
    if not np.isfinite([args.threshold,args.floor]).all():
        raise ValueError('invalid threshold')
    data = np.empty((args.chains,args.count,3,n))
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/'sample'
        src = Path(__file__).with_name('layer_sampler.cc')
        if subprocess.run(['c++','-std=c++17','-O3',str(src),'-o',str(exe)]).returncode:
            raise ValueError('C++17 compiler required')
        for i in range(args.chains):
            cmd = [exe,n,args.beta,args.count,args.burn,args.seed+i,i%2]
            proc = subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE)
            if proc.returncode:
                raise ValueError('sampler failed')
            data[i] = np.fromstring(proc.stdout,sep=' ').reshape(args.count,3,n)
    m,s,z = calibrate(data)
    return dict(settings=vars(args),train_mean=m,train_scale=s,
                validation=measure(z,args.threshold,args.window,args.rule,args.floor))
