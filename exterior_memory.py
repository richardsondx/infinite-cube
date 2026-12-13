"""Estimate exterior prediction and residual memory of periodic Wilson planes."""
from pathlib import Path
import subprocess
import tempfile
import numpy as np


def statistics(rows, slopes, threshold, width):
    # axes: chains, parents, slabs, parent + 3 depths in each stream
    base = rows[...,0]
    event = base>=threshold
    var = base.var()
    if var<=0:
        raise ValueError("constant parent plane")
    prediction = neighbors(base,width)@slopes
    lower = 1-((base-prediction).var()/var)
    a,b = rows[...,1:4],rows[...,4:]
    axes = (0,1,2)
    # At stationarity both endpoints have the original marginal law.
    upper = 1-((a-b)**2).mean(axis=axes)/(2*var)
    hit = (a>=threshold).astype(float)
    hit2 = (b>=threshold).astype(float)
    totals = (hit+hit2).sum(axis=axes)
    both = (hit*hit2).sum(axis=axes)
    return dict(partner_hit=[float(2*t/u) if u else None for t,u in zip(both,totals)],
                rows=int(base.size),parent_hits=int(event.sum()),
                linear_score=float(lower),depth_scores=upper.tolist(),
                endpoint_hits=[hit.sum(axis=axes).tolist(),hit2.sum(axis=axes).tolist()],
                paired_hit_fraction=(hit*hit2).mean(axis=axes).tolist(),
                parent_hit_fraction=float(event.mean()),
                redraw_means=[a.mean(axis=axes).tolist(),b.mean(axis=axes).tolist()])


def neighbors(x,width):
    # Width one needs two forward planes: the preceding face touches the slab.
    return np.stack([np.roll(x,-2 if width==1 else 1,axis=2),np.roll(x,-1,axis=2)],axis=-1)


def summarize(data,threshold,width):
    if (data.ndim!=4 or data.shape[-1]!=7 or len(data)<6 or len(data)%2
            or width<1 or data.shape[2]<(4 if width==1 else 2) or data.shape[1]<1 or not np.isfinite(data).all()
            or not np.isfinite(threshold)):
        raise ValueError('need >=6 even chains, enough exterior slabs, seven finite scores and finite threshold')
    half = len(data)//2
    train = data[:half,...,0]
    m,s = float(train.mean()),float(train.std())
    if s<=0:
        raise ValueError('constant training field')
    z = (train-m)/s
    slopes = np.linalg.lstsq(neighbors(z,width).reshape(-1,2),z.ravel(),rcond=None)[0]
    test = (data[half:]-m)/s
    result = statistics(test,slopes,threshold,width)
    loo = [statistics(np.delete(test,i,axis=0),slopes,threshold,width) for i in range(half)]
    for key in ('linear_score','depth_scores','paired_hit_fraction'):
        se = np.std([r[key] for r in loo],axis=0)*np.sqrt(half-1)
        result[key+'_chain_se'] = se.tolist()
    return dict(train_mean=m,train_scale=s,slopes=slopes.tolist(),validation=result)


def add_arguments(p):
    for key,val in dict(side=6,width=2,count=24,burn=30,chains=6,seed=53).items():
        p.add_argument('--'+key,type=int,default=val)
    p.add_argument('--beta',type=float,default=1.)
    p.add_argument('--threshold',type=float,default=2.)


def run_from_args(args):
    n,w = args.side,args.width
    if n%2 or not 4<=n<=24 or w<1 or n%w or n//w<2:
        raise ValueError('even side 4..24, width must divide side into at least 2 slabs')
    if not 0<=args.beta<=100 or not np.isfinite(args.threshold):
        raise ValueError('invalid coupling or threshold')
    if not 6<=args.chains<=32 or args.chains%2 or not 0<=args.seed<=2**64-args.chains:
        raise ValueError('need even chains 6..32 and valid seeds')
    if not 1<=args.count<=100000 or not 0<=args.burn<=100000 or args.chains*args.count*n//w>2000000:
        raise ValueError('invalid or excessive sample size')
    data = np.empty((args.chains,args.count,n//w,7))
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/'sample'
        src = Path(__file__).with_name('exterior_sampler.cc')
        if subprocess.run(['c++','-O3','-std=c++17',str(src),'-o',str(exe)]).returncode:
            raise ValueError('C++17 compiler required')
        for i in range(args.chains):
            cmd=[exe,n,w,args.beta,args.count,args.burn,args.seed+i,i%2]
            proc=subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE)
            if proc.returncode:
                raise ValueError('sampler failed')
            data[i]=np.fromstring(proc.stdout,sep=' ').reshape(args.count,n//w,7)
    return dict(settings=vars(args),depths=[1,2,4],scope='finite sampling only',
                **summarize(data,args.threshold,w))
