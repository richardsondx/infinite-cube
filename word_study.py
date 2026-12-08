"""Acquire finite gauge-invariant word Gram matrices at fixed physical times.

Independent-chain centering removes a finite periodic ensemble mean, not the
selected Yang–Mills vacuum. Floating measurements are exploratory only.
"""
from __future__ import annotations
import argparse, json, math
from pathlib import Path
import numpy as np
from wilson4d import Wilson4D
from wilson_study import lattice_lag

FIELDS=('equal_time','reference','test')

def antisym_part(a):
    return a-a.T

def chain_matrices(obs,lags):
    """All time-origin paired products: preserve the full test span."""
    assert obs.ndim==2 and max(lags)<=len(obs)//2
    return tuple((obs.T@np.roll(obs,-lag,axis=0))/len(obs) for lag in lags)

def centered_matrix_mean(means,mats):
    """Use cross-chain outer products only; inputs have chain as first axis."""
    n=len(means)
    if n<2: raise ValueError("need at least two independent chains for centering")
    u=np.sum(means,axis=0)
    center=(np.outer(u,u)-means.T@means)/(n*(n-1))
    raw=np.mean(mats,axis=0)-center
    return (raw+raw.transpose(0,2,1))/2

def heldout(train,validation,matrices,rtol=1e-8):
    """Find worst direction in training only; grade separately on held-out chains."""
    G0,Gt=train[1:3]
    e,U=np.linalg.eigh(G0)
    floor=max(float(max(abs(e),default=0))*rtol,1e-14)
    keep=e>floor
    if not keep.any():return {"status":"ungraded","reason":"training reference has no resolved positive directions"}
    X=U[:,keep]/np.sqrt(e[keep])
    y,V=np.linalg.eigh(X.T@Gt@X)
    coeff=X@V[:,-1]; coeff=coeff/np.linalg.norm(coeff)
    sample=np.einsum("i,kij,j->k",coeff,validation,coeff)
    mean,raw=matrices
    indiv=[]
    if len(mean)>=3:
        for i in range(len(mean)):
            q=centered_matrix_mean(np.delete(mean,i,axis=0),np.delete(raw,i,axis=0))
            indiv.append(np.einsum("i,kij,j->k",coeff,q,coeff))
    cov=None
    if indiv:
        a=np.array(indiv)
        a=a-a.mean(axis=0)
        cov=(len(a)-1)/len(a)*(a.T@a)
    return {
        "status":"held-out exploratory direction; not a certificate",
        "train_numerical_rank":int(keep.sum()),
        "train_discarded_dimensions":int((~keep).sum()),
        "train_negative_eigenvalues":int((e< -floor).sum()),
        "train_max_generalized_rayleigh":float(y[-1]),
        "coefficients":coeff.tolist(),
        "holdout_reference_norm_sq":float(sample[1]),
        "holdout_later_pairing":float(sample[2]),
        "holdout_fixed_direction_jackknife_covariance":cov.tolist() if cov is not None else None,
        "holdout_ratio":float(sample[2]/sample[1]) if sample[1]>0 and (cov is None or sample[1]>2*math.sqrt(max(0,cov[1,1]))) else None,
    }

def run_word_study(group="SU2",shape=(12,4,4,4),beta=2.5,spacing=.25,tau=.5,prefilter=.25,
                   level=1,count=5,chains=8,sweeps=16,burn=8,thin=2,seed=47,step=.35,strict_lags=True,
                   beta_temporal=None,beta_spatial=None,spacing_spatial=None,*,
                   family=None,family_names=None,spatial_origin=None):
    from loop_words import enumerate_words,evaluate_family
    shape=tuple(shape)
    if len(shape)!=4 or any(x<2 or x%2 for x in shape):raise ValueError("shape needs four even extents at least 2")
    if not isinstance(chains,int) or not 8<=chains<=128 or chains%4 or not 0<=burn<sweeps or not 1<=thin<=sweeps:
        raise ValueError("use 8..128 chains divisible by four and valid burn/thin")
    if not 1<=count<=36 or not 1<=level<=9 or math.prod(shape)*sweeps*chains>12_000_000:
        raise ValueError("bounded pilot: count 1..36, level 1..9, at most twelve million site-sweeps")
    lag=lattice_lag(tau,spacing,shape[0],strict_lags)
    spatial_spacing=spacing if spacing_spatial is None else spacing_spatial
    if not math.isfinite(spatial_spacing) or spatial_spacing<=0:
        raise ValueError("spacing_spatial must be finite and positive")
    if not math.isfinite(prefilter) or prefilter<0:
        raise ValueError("prefilter must be finite and nonnegative")
    start=2*lattice_lag(prefilter,spacing,shape[0],strict_lags) if prefilter else 0
    if start+lag>shape[0]//2:raise ValueError("later lag exceeds half the temporal extent")
    words=(tuple(enumerate_words(level,limit=count+1))[1:count+1] if family is None else tuple(family))
    if len(words)>36 or (family_names is not None and
            (len(family_names)!=len(words) or len(set(family_names))!=len(words))):
        raise ValueError("custom family needs up to 36 uniquely labelled words")
    if not words:raise ValueError("no centered probes generated")
    bounds=[w.bounds for w in words]
    lower=np.min([b[0] for b in bounds],axis=0)
    upper=np.max([b[1] for b in bounds],axis=0)
    if lower[0]!=0 or upper[0]!=0:raise ValueError("word study requires purely spatial words")
    if any(int(upper[i]-lower[i])>=shape[i] for i in (1,2,3)):
        raise ValueError("spatial box cannot fit the selected words without wraparound")
    xyz=(tuple((shape[i]-1-int(lower[i])-int(upper[i]))//2 for i in (1,2,3))
         if spatial_origin is None else tuple(spatial_origin))
    if len(xyz)!=3 or any(not 0<=xyz[i-1]+lower[i]<=xyz[i-1]+upper[i]<shape[i] for i in (1,2,3)):
        raise ValueError("spatial origin and words must stay inside the box")
    records=[]
    for j,child in enumerate(np.random.SeedSequence(seed).spawn(chains)):
        child_seed=int(child.generate_state(1,dtype=np.uint64)[0])
        w=Wilson4D(group,shape,beta,child_seed,step,j%2==0,beta_temporal=beta_temporal,beta_spatial=beta_spatial)
        if j==0:
            pieces=("real",) if w.group=="SU2" else ("real","imag")
            ids=tuple(g.id for g in words) if family_names is None else tuple(family_names)
            names=[f"{component}:{label}" for component in pieces for label in ids]
        m=np.zeros(len(names))
        G=np.zeros((3,len(names),len(names)))
        seen=0; acc=0
        for i in range(sweeps):
            a=w.sweep()
            if i<burn:continue
            acc+=a
            if (i-burn)%thin:continue
            F=np.stack([evaluate_family(w.links,words,(t,*xyz),allow_wrap=False) for t in range(shape[0])])
            F=np.concatenate([getattr(F,name) for name in pieces],axis=1)
            m+=F.mean(axis=0)
            G+=np.array(chain_matrices(F,(0,start,start+lag)))
            seen+=1
        records.append({"seed":child_seed,"start":"hot" if j%2==0 else "cold","records":seen,"acceptance":acc/(sweeps-burn),
                        "raw_mean":(m/seen).tolist(),"raw_lag_matrices":(G/seen).tolist()})
    values=np.array([r['raw_mean'] for r in records]); raw=np.array([r['raw_lag_matrices'] for r in records])
    train=centered_matrix_mean(values[:chains//2],raw[:chains//2])
    test=centered_matrix_mean(values[chains//2:],raw[chains//2:])
    f=centered_matrix_mean(values,raw)
    return {
        "provenance":"empirical-monte-carlo",
        "scope":"finite periodic Wilson empirical centered Gram; not selected vacuum, not a proof",
        "model":w.group,"shape":shape,"spacing":spacing,**w.coupling_metadata(),"site_origin":xyz,
        "spacing_temporal":spacing,"spacing_spatial":spatial_spacing,
        "physical_extents":[shape[0]*spacing,*(v*spatial_spacing for v in shape[1:])],
        "time_lags_sites":[0,start,start+lag],"physical_lags":[0,start*spacing,(start+lag)*spacing],
        "word_labels":names,"words":[x.to_dict() for x in words],
        "G0":f[1].tolist(),"Gtau":f[2].tolist(),"equal_time_G":f[0].tolist(),
        "train_G0":train[1].tolist(),"train_Gtau":train[2].tolist(),
        "holdout_G0":test[1].tolist(),"holdout_Gtau":test[2].tolist(),
        "heldout_witness":heldout(train,test,(values[chains//2:],raw[chains//2:])),
        "chain_records":records,"verdict":"exploratory only; no physical mass gap inferred",
    }

def add_arguments(p):
    p.add_argument('--group',default='SU2',choices=['SU2','SU3'])
    p.add_argument('--shape',nargs=4,type=int,default=(12,4,4,4),metavar=('T','X','Y','Z'))
    for k,v in {'beta':2.5,'spacing':.25,'tau':.5,'prefilter':.25,'step':.35,'spacing-spatial':None,'beta-temporal':None,'beta-spatial':None}.items():
        p.add_argument('--'+k,type=float,default=v)
    for k,v in {'level':1,'count':5,'chains':8,'sweeps':16,'burn':8,'thin':2,'seed':47}.items():
        p.add_argument('--'+k,type=int,default=v)
    p.add_argument('--allow-rounded-lags',action='store_true')
    p.add_argument('--out',type=Path)

def run_from_args(a):
    p=vars(a).copy()
    out=p.pop('out')
    p['strict_lags']=not p.pop('allow_rounded_lags')
    result=run_word_study(**p)
    if out:
        out.parent.mkdir(parents=True,exist_ok=True)
        out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    print(json.dumps(run_from_args(p.parse_args()),indent=2,allow_nan=False))
