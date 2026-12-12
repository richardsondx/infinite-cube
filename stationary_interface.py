"""One-start conditional energy brackets (empirical unless outer integrals are certified)."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from interface_variance import geometry, features, masked_sweep, LABELS
from interface_gram import diagnose
from su2_heatbath import SU2Heatbath


def visible_columns(words, mask):
    """Only gauge-invariant columns unaffected by this update may be predictors."""
    is_visible = [not any(mask[key[:4]] for key, _ in word) for word in words]
    a,b=is_visible
    return [i for i, keep in enumerate((a,b,a and b)) if keep]


def outer_draws(shape, beta, stream, hot, samples, burn, thin):
    lat=SU2Heatbath("SU2",shape,beta,seed=stream,hot=hot)
    for _ in range(burn):
        lat.sweep()
    for _ in range(samples):
        for _ in range(thin):
            lat.sweep()
        yield lat.links.copy()


def holdout_bounds(lat, originals, words, masks, horizons, train, outer_stream):
    dimension=train.shape[1]
    low=np.zeros((len(masks),len(horizons),dimension,dimension))
    high=np.zeros((len(masks),dimension,dimension))
    fit=[]
    for mask in masks:
        cols=visible_columns(words,mask)
        predictors=np.column_stack((np.ones(len(train)),train[:,cols]))
        # Every fit, even a poor one, is a legitimate exterior-measurable predictor.
        fit.append((cols,np.linalg.lstsq(predictors,train,rcond=None)[0]))
    for state in originals:
        f=features(state,words)
        for j,mask in enumerate(masks):
            cols, coeff=fit[j]
            err=f-np.r_[1.,f[cols]]@coeff
            high[j]+=np.outer(err,err)
            lat.links[:]=state
            lat.rng=np.random.default_rng(outer_stream.spawn(1)[0])
            l=0
            for k in range(1,horizons[-1]+1):
                # A sweep followed by its adjoint is a positive reversible P on the conditional law.
                masked_sweep(lat,mask)
                masked_sweep(lat,mask,reverse=True)
                if k==horizons[l]:
                    changed=f-features(lat.links,words)
                    low[j,l]+=np.outer(changed,changed)/2
                    l+=1
    return low/len(originals),high/len(originals)


def experiment(shape,block,width,beta,seed,samples,burn,thin,horizons,frozen=None):
    shape,block=tuple(shape),tuple(block)
    horizons=tuple(horizons)
    if (not horizons or any(k<=0 for k in horizons) or tuple(sorted(set(horizons)))!=horizons
        or not 8<=samples<=128 or min(burn,thin)<1 or not math.isfinite(beta) or beta<0):
        raise ValueError("need strictly increasing positive horizons and bounded positive sampling parameters")
    words,owners,boxes=geometry(shape,block,width)
    masks=[np.logical_or.reduce(boxes)]+boxes
    if math.prod(shape)*(2*(burn+samples*thin)+4*samples*len(masks)*horizons[-1])>30_000_000:
        raise ValueError("pilot work cap exceeded")
    train_seed,test_seed,inner_a,inner_b=np.random.SeedSequence(seed).spawn(4)
    sample_a=list(outer_draws(shape,beta,train_seed,True,samples,burn,thin))
    sample_b=list(outer_draws(shape,beta,test_seed,False,samples,burn,thin))
    train=np.asarray([features(s,words) for s in sample_a])
    lat=SU2Heatbath("SU2",shape,beta)
    discovery,_=holdout_bounds(lat,sample_a,words,masks,horizons,train,inner_a)
    fitted=diagnose(discovery[0,-1],discovery[1:,-1].sum(axis=0),coarse=2)
    lo,hi=holdout_bounds(lat,sample_b,words,masks,horizons,train,inner_b)
    c=frozen if frozen is not None else fitted.get("candidate")
    if c is not None:
        c=np.asarray(c,dtype=float)
        if c.shape!=(3,) or not np.isfinite(c).all() or np.max(np.abs(c))==0:
            raise ValueError("frozen vector must be a nonzero finite three-coordinate vector")
        c=c/np.max(np.abs(c))
    g_lo,d_lo=lo[0],lo[1:].sum(axis=0)
    g_hi,d_hi=hi[0],hi[1:].sum(axis=0)
    rows=[]
    for i,k in enumerate(horizons):
        row={"paired_sweeps":k,"G_lower_estimate":g_lo[i].tolist(),"D_lower_estimate":d_lo[i].tolist(),
             "min_eigen_G_upper_minus_lower":float(np.linalg.eigvalsh(g_hi-g_lo[i])[0]),
             "min_eigen_D_upper_minus_lower":float(np.linalg.eigvalsh(d_hi-d_lo[i])[0])}
        if c is not None:
            gl,dl,gu,du=(float(c@a@c) for a in (g_lo[i],d_lo[i],g_hi,d_hi))
            row["frozen_direction"]={"G_lower":gl,"D_lower":dl,"G_upper":gu,"D_upper":du,
                                    "ratio_lower_estimate":dl/gu if gu>0 else None,
                                    "ratio_upper_estimate":du/gl if gl>0 else None}
        scale=max(float(np.max(np.abs(g_hi))),float(np.max(np.abs(d_hi))),np.finfo(float).tiny)
        row["estimated_order_violation"] = min(row["min_eigen_G_upper_minus_lower"],
                                                row["min_eigen_D_upper_minus_lower"]) < -1.e-10*scale
        if c is not None:
            lo_r=row["frozen_direction"]["ratio_lower_estimate"]
            hi_r=row["frozen_direction"]["ratio_upper_estimate"]
            row["estimated_frozen_bracket_crossed"] = lo_r is not None and hi_r is not None and lo_r > hi_r
        rows.append(row)
    return {"kind":"wilson-interface-stationary-diagnostic-v1","registry":LABELS,
            "shape":shape,"block":block,"width":width,"window_block_owners":owners,
            "beta":beta,"seed":seed,"samples_per_split":samples,"burn":burn,"thin":thin,
            "candidate":None if c is None else c.tolist(),"candidate_was_supplied":frozen is not None,
            "G_upper_estimate":g_hi.tolist(),"D_upper_estimate":d_hi.tolist(),"horizons":rows,
            "scope":"Conditional matrix bounds in expectation under stationary outer law; this output uses unverified outer Monte Carlo and has no rigorous interval or threshold verdict.",
            "status":"incompatible_empirical_brackets" if any(r["estimated_order_violation"] for r in rows)
                     else "diagnostic_only",
            "markov_steps_are_physical_time":False,"equilibration_certified":False}


def cli(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shape",type=int,nargs=4,default=(2,4,2,2))
    p.add_argument("--block",type=int,nargs=4,default=(2,2,2,2))
    for k,v in [("width",1),("seed",37),("samples",24),("burn",25),("thin",2)]:
        p.add_argument("--"+k, type=int,default=v)
    p.add_argument("--beta",type=float,default=2)
    p.add_argument("--horizons",type=int,nargs="+",default=(1,4,12))
    p.add_argument("--frozen",type=float,nargs=3)
    p.add_argument("--out",type=Path)
    args=vars(p.parse_args(argv));out=args.pop("out")
    try:
        s=json.dumps(experiment(**args),indent=2,allow_nan=False)+"\n"
        if out: out.write_text(s)
        else: print(s,end="")
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    return 0
