"""Resolve collective Wilson square correlations by physical spatial momentum."""
from __future__ import annotations
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

import numpy as np

from physical_loop_study import quantity, cells, integer
from spectral_ledger import bessel_interval
from wilson4d import Wilson4D

PLANES=((1,2),(1,3),(2,3))
LABELS=("xy","xz","yz")
A1=np.array([1.,1.,1.])/np.sqrt(3)
E=np.array([[1.,1.],[-1.,1.],[0.,-2.]])/np.sqrt([2,6])


def dagger(u):
    return u.swapaxes(-1,-2).conj()


def square_fields(links,width):
    """Three real normalized traces over each entire spatial time slice."""
    paths={}
    for axis in (1,2,3):
        u=links[...,axis,:,:]
        path=u.copy()
        for step in range(1,width):
            path=path @ np.roll(u,-step,axis=axis)
        paths[axis]=path
    out=[]
    for i,j in PLANES:
        u,v=paths[i],paths[j]
        loop=u @ np.roll(v,-width,axis=i) @ dagger(np.roll(u,-width,axis=j)) @ dagger(v)
        out.append(np.trace(loop,axis1=-2,axis2=-1).real/links.shape[-1])
    return np.stack(out,axis=-1)


def modes(field,bins,width):
    """Unitary spatial FFT; orient the phases at geometric square centers."""
    ext=field.shape[1:4]
    grid=np.fft.fftn(field,axes=(1,2,3),norm="ortho")
    out=[]
    for bin_ in bins:
        frac=np.array(bin_)/np.array(ext)
        phase=np.exp(-1j*np.pi*width*np.array([frac[i-1]+frac[j-1] for i,j in PLANES]))
        out.append(grid[:,bin_[0],bin_[1],bin_[2],:]*phase)
    return np.stack(out,axis=1)  # time, mode, orientation


def raw_pairs(samples,lags):
    return np.array([np.einsum("tmi,tmj->mij",samples.conj(),np.roll(samples,-j,axis=0))/len(samples)
                     for j in lags])


def center(means,raw):
    """Cross-chain subtraction; never subtract each spatial slice's own mean."""
    n=len(means)
    if n<2:
        raise ValueError("need two independent chains for centering")
    total=means.sum(axis=0)
    cross=(np.einsum("mi,mj->mij",total.conj(),total)
           -np.einsum("cmi,cmj->mij",means.conj(),means))/(n*(n-1))
    g=raw.mean(axis=0)-cross
    return (g+dagger(g))/2


def direction(g0,gt,rtol=1e-8):
    e,u=np.linalg.eigh(g0)
    tol=max(1e-14,rtol*max(abs(e)))
    pos=e>tol
    meta={"dimension":len(e),"resolved_rank":int(pos.sum()),
          "negative_reference_directions":int((e< -tol).sum()),
          "reference_eigenvalues":e.tolist()}
    if not pos.any():
        return None,None,meta
    x=u[:,pos]/np.sqrt(e[pos])
    eig,vec=np.linalg.eigh(x.conj().T@gt@x)
    v=x@vec[:,-1]
    peak=v[np.argmax(np.abs(v))]
    v=v/(peak/abs(peak))  # deterministic phase convention for visual pattern
    return float(eig[-1]),v/np.linalg.norm(v),meta


def component(z):
    z=np.asarray(z)
    return {"real":z.real.tolist(),"imag":z.imag.tolist()}


def audit_fixed(means,raw,where,v,q,depth,initializations=None):
    def project(m,r):
        g=center(m,r)[:,where]
        return np.einsum("i,kij,j->k",v.conj(),g,v).real
    n=len(means)
    p=project(means,raw)
    rep=np.array([project(np.delete(means,i,0),np.delete(raw,i,0)) for i in range(n)])
    df=rep-rep.mean(axis=0)
    cov=(n-1)/n*(df.T@df)
    contrast=q*p[0]-p[1]
    se=math.sqrt(max(0,q*q*cov[0,0]+cov[1,1]-2*q*cov[0,1]))
    span=[float(contrast-2*se),float(contrast+2*se)]
    resolved=p[0]>2*math.sqrt(max(0,cov[0,0]))
    verdict="inconclusive"
    if resolved and se>0 and span[1]<0:
        verdict="exploratory violation for this frozen direction"
    elif resolved and se>0 and span[0]>0:
        verdict="exploratory consistency for this frozen direction only"
    ans={"equal_time_reference":float(p[0]),"later_pairing":float(p[1]),
         "ratio":float(p[1]/p[0]) if resolved else None,
         "contrast_sensitivity_range":span,"verdict":verdict}
    if initializations is not None:
        hot=np.asarray([h=="hot" for h in initializations])
        if hot.any() and (~hot).any():
            ch=means[:,where]@v
            gap=float(abs(np.mean(ch[hot])-np.mean(ch[~hot])))
            rel=gap/math.sqrt(p[0]) if p[0]>0 else None
            ans["initialization_split"]={"absolute_mean_difference":gap,"relative_to_reference_rms":rel,
                "warning_threshold":0.5,
                "note":"heuristic diagnostic only; agreement does not certify equilibrium"}
            if rel is not None and rel>0.5:
                ans["verdict"]="ungraded: hot/cold initialization split is large"
    if depth is not None:
        # The mixing/thermal errors are not controlled here, so preserve even
        # negative moment estimates instead of pretending physical positivity.
        ans["vacuum_filter_empirical_moments"]=(p[:-2]-2*p[1:-1]+p[2:]).tolist()
        ans["negative_filtered_moments"]=sum(x<0 for x in ans["vacuum_filter_empirical_moments"])
    return ans


def incidence_symbol(k):
    c1,c2,c3=2*np.cos(np.asarray(k)/2)
    return np.array([[c2,c3,0],[c1,0,c3],[0,c1,c2]])


def omitted_spin_anchor():
    # First omitted spin j=1 above cutoff j=1/2, exact zero-spatial Wilson
    # plaquette norm lower bound at a fixed two-step shallow block.
    out=[]
    for beta in (8,32,128):
        lo,hi=bessel_interval(3,F(beta),beta+24)
        nlo,nhi=bessel_interval(1,F(beta),beta+24)
        lower=(lo/nhi)**8
        upper=(hi/nlo)**8
        if out:
            assert lower>previous
        previous=upper
        out.append({"beta_temporal":beta,"blocks_in_lattice_steps":2,
                    "lower_bound_rounded_down":math.floor(lower*10**8)/10**8})
    return out


def regression():
    q=F(3,4)
    # Exact local diagonal .5, exact collective .9. The witnesses have
    # positive-contraction spectra, not arbitrary invalid correlation matrices.
    alone=F(1,2)
    b=F(2,5)
    combined=alone+b
    assert alone<q<combined<1 and alone-b>0
    # Exact k=0 and Nyquist signed coefficients of the actual electric-anchor
    # second-order gap matrix; not an interacting continuum computation.
    h=lambda v:F(3,280)-F(v,168)
    expect=[[h(x) for x in a] for a in ((16,4,4),(8,8,0),(0,0,0))]
    for k,vals in zip(((0,0,0),(np.pi,0,0),(np.pi,)*3),expect):
        B=incidence_symbol(k)
        C=3/280*np.eye(3)-B.T@B/168
        assert np.allclose(np.linalg.eigvalsh(C),list(map(float,vals)))
    return {"individual_q":str(alone),"collective_q":str(combined),"passing_threshold":str(q),
            "k0_gap_curvature":[str(x) for x in expect[0]],
            "nyquist_axis_gap_curvature":[str(x) for x in expect[1]],
            "nyquist_corner_gap_curvature":[str(x) for x in expect[2]],
            "momentum_control":{"kernel":"1/2 + (2/5)cos(k_x)",
                                "origin":"9/10","x_nyquist":"1/10","y_nyquist":"9/10"},
            "omitted_spin_anchor":omitted_spin_anchor(),
            "scope":"exact model and electric-anchor regressions, not a continuum bound"}


def run_from_args(a):
    if a.regression:
        return regression()
    shape=tuple(a.shape)
    if len(shape)!=4 or any(s<2 or s%2 for s in shape) or math.prod(shape)>65536:
        raise ValueError("shape must have four even extents >=2 and <=65536 sites")
    dx=quantity(a.spacing,"spacing")
    dt=quantity(a.spacing_temporal if a.spacing_temporal is not None else a.spacing,"spacing_temporal")
    width=cells(quantity(a.loop_width,"loop width"),dx,"loop width")
    lag=cells(quantity(a.tau,"tau"),dt,"tau")
    if width>=min(shape[1:]):
        raise ValueError("loop width must be smaller than every spatial period")
    depth=a.ledger_depth
    if depth is not None:
        integer(depth,"ledger depth",0,20)
    lags=tuple(lag*j for j in range(2 if depth is None else depth+3))
    if lags[-1]>shape[0]//2:
        raise ValueError("latest physical lag exceeds half the periodic temporal extent")
    ch=integer(a.chains,"chains",8,128)
    integer(a.sweeps,"sweeps",1,10000)
    integer(a.burn,"burn",0,a.sweeps-1)
    integer(a.thin,"thin",1,a.sweeps)
    integer(a.seed,"seed",0,2**64-1)
    if ch%4 or math.prod(shape)*ch*a.sweeps>12_000_000:
        raise ValueError("chains divisible by four; cap twelve million site-sweeps")
    if not 0<a.q<1:
        raise ValueError("q must be in (0,1)")
    bins=[tuple(b) for b in (a.momentum or [(0,0,0)])]
    if len(bins)>16 or len(set(bins))!=len(bins) or any(
        not all(-L//2<=n<L//2 for n,L in zip(bin_,shape[1:])) for bin_ in bins):
        raise ValueError("use up to 16 distinct principal momentum bins (-N/2 <= n < N/2)")
    sampler=Wilson4D
    if a.sampler=="heatbath":
        from su2_heatbath import SU2Heatbath
        sampler=SU2Heatbath
    means=[];raw=[];meta=[]
    for i,child in enumerate(np.random.SeedSequence(a.seed).spawn(ch)):
        seed=int(child.generate_state(1,dtype=np.uint64)[0])
        w=sampler(a.group,shape,a.beta,seed,a.step,i%2==0,beta_temporal=a.beta_temporal,beta_spatial=a.beta_spatial)
        m=np.zeros((len(bins),3),complex);r=np.zeros((len(lags),len(bins),3,3),complex)
        seen=0
        for j in range(a.sweeps):
            w.sweep()
            if j<a.burn or (j-a.burn)%a.thin:
                continue
            s=modes(square_fields(w.links,width),bins,width)
            m+=s.mean(axis=0);r+=raw_pairs(s,lags);seen+=1
        means.append(m/seen);raw.append(r/seen)
        meta.append({"seed":seed,"retained_configurations":seen,"initialization":"hot" if i%2==0 else "cold"})
    means=np.array(means);raw=np.array(raw);cut=ch//2
    train=center(means[:cut],raw[:cut]);held=center(means[cut:],raw[cut:])
    info=[];wins=[]
    for j,bin_ in enumerate(bins):
        g0,gt=train[:2,j]
        score,v,diagnostic=direction(g0,gt)
        diag0=g0.diagonal().real;diagt=gt.diagonal().real
        diag_tol=max(1e-14,1e-8*float(np.max(np.abs(diagnostic["reference_eigenvalues"]))))
        if score is not None:
            wins.append((score,j,v))
        item={"bin":bin_,"physical_k":[2*np.pi*x/(float(dx)*n) for x,n in zip(bin_,shape[1:])],
              "training_gram":component(train[:,j]),"holdout_gram":component(held[:,j]),
              "training_metric":diagnostic,"training_full_max_ratio":score,
              "training_diagonal_ratios":[float(t/g) if g>diag_tol else None for g,t in zip(diag0,diagt)]}
        if bin_==(0,0,0) and shape[1]==shape[2]==shape[3]:
            val=float(np.vdot(A1,g0@A1).real)
            dd,_,ee=direction(E.T@g0@E,E.T@gt@E)
            item["cubic_zero_momentum"]={"scalar_training_ratio":float(np.vdot(A1,gt@A1).real)/val if val>diag_tol else None,
                                         "traceless_training_max_ratio":dd,"traceless_metric":ee,
                                         "note":"full orientation audit retained; sampling need not enforce cubic block diagonal"}
        info.append(item)
    frozen=None
    if wins:
        s,j,v=max(wins,key=lambda row:(row[0],-row[1]))
        frozen={"bin":bins[j],"training_ratio":s,"orientation_coefficients":component(v),
                "holdout":audit_fixed(means[cut:],raw[cut:],j,v,a.q,depth,[r["initialization"] for r in meta[cut:]]),
                "pattern_recipe":"draw Re(coefficient[plane] * exp(-i k dot plaquette_center)); a common phase does not change the ratio"}
    o={"kind":"empirical-collective-wilson","sampler":a.sampler,"shape":shape,"group":w.group,**w.coupling_metadata(),
       "spacing_spatial":str(dx),"spacing_temporal":str(dt),"physical_spatial_periods":[str(dx*n) for n in shape[1:]],
       "loop_side_cells":width,"physical_loop_side":str(dx*width),
       "euclidean_lag_cells":lags,"physical_lags":[str(dt*l) for l in lags],
       "channels":LABELS,"q":a.q,"modes":info,"frozen_training_winner":frozen,
       "training_chains":meta[:cut],"holdout_chains":meta[cut:],
       "uncertainty":"2x delete-one-whole-chain sensitivity only. Finite-periodic Monte Carlo; no equilibrium, thermal, continuum, total-family or confidence certificate."}
    if a.out:
        a.out.parent.mkdir(parents=True,exist_ok=True)
        tmp=a.out.with_name(a.out.name+".tmp")
        tmp.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
        tmp.replace(a.out)
    return o


def add_arguments(p):
    p.add_argument("--regression",action="store_true")
    p.add_argument("--shape",type=int,nargs=4,default=(8,4,4,4))
    p.add_argument("--group",choices=("SU2","SU3"),default="SU2")
    p.add_argument("--sampler",choices=("metropolis","heatbath"),default="metropolis")
    p.add_argument("--spacing",type=F,default=F(1,2))
    p.add_argument("--spacing-temporal",type=F)
    p.add_argument("--tau",type=F,default=F(1))
    p.add_argument("--loop-width",type=F,default=F(1))
    p.add_argument("--momentum",type=int,nargs=3,action="append")
    p.add_argument("--ledger-depth",type=int,help="add exploratory second-difference moments through this depth")
    p.add_argument("--beta",type=float,default=2.2)
    p.add_argument("--beta-temporal",type=float)
    p.add_argument("--beta-spatial",type=float)
    p.add_argument("--step",type=float,default=.35)
    p.add_argument("--q",type=float,default=.75)
    for k,v in dict(chains=8,sweeps=12,burn=6,thin=2,seed=47).items():
        p.add_argument("--"+k,type=int,default=v)
    p.add_argument("--out",type=Path)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2,allow_nan=False))
    except (OSError,ValueError) as exc:
        p.error(str(exc))
