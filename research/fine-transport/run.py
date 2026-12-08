"""Temperature pilot followed by independent fine-grid holdouts of one frozen mode."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata
from collective_study import audit_fixed,center,raw_pairs

SHAPE=(16,8,8,8)
WIDTH=4
LAGS=(0,2,4,6,8)
V=np.array([.8008507130576127,.4735327814340093,.3666126570407575])
V/=np.linalg.norm(V)
Q=.75
LADDERS={
    "narrow":(2.385,2.400,2.415,2.430,2.445,2.460),
    "dense":tuple(round(2.385+.075*j/8,6) for j in range(9)),
    "wider":(2.325,2.343,2.361,2.379,2.397,2.415,2.433,2.448,2.460),
}


def rhat_split(x):
    x=np.asarray(x,dtype=float)
    n=x.shape[1]//2
    u=np.concatenate([x[:,:n],x[:,-n:]],axis=0)
    vals=[]
    for y in (u,np.abs(u-np.median(u))):
        a=ndtri((rankdata(y.ravel())-3/8)/(y.size+1/4)).reshape(y.shape)
        var=np.var(a,axis=1,ddof=1).mean()
        if var<=0:
            return None
        vals.append(float(np.sqrt((n-1)/n+np.var(a.mean(axis=1),ddof=1)/var)))
    return max(vals)


def resume_safe_write(out,name,obj):
    serialized=json.dumps(obj,indent=2,allow_nan=False)+"\n"
    # Unique campaign directory is mandatory; exclusive creation prevents clobber.
    with (out/name).open("x") as f:
        f.write(serialized)


def swap_log(b0,b1,s0,s1):
    return (b1-b0)*(s0-s1)


def coherent_chain(job):
    from fast_su2 import FastSU2
    ladder,seed,hot,burn,kept,thin,how_center,shape=job
    streams=np.random.SeedSequence(seed).spawn(len(ladder)+1)
    systems=[FastSU2(shape,t,int(s.generate_state(1,dtype=np.uint64)[0]),hot)
             for t,s in zip(ladder,streams)]
    if any(tuple(s.shape)!=shape for s in systems):
        raise RuntimeError("native replica shape differs from requested worker geometry")
    rng=np.random.default_rng(streams[-1])
    trial=np.zeros(len(ladder)-1,dtype=int)
    okay=trial.copy()
    labels=list(range(len(ladder)))
    stages=[0]*len(ladder)
    stages[-1]=1
    trips=trips_after_burn=visits_hot_after_burn=0
    M=np.zeros((1,3));Raw=np.zeros((len(LAGS),1,3,3))
    last_stage=np.zeros(len(ladder),int)
    times=[]
    ts=[]
    track=[]
    for i in range(burn+kept*thin):
        for s in systems:
            s.sweep()
        scores=[s.score() for s in systems]
        for j in range(i%2,len(ladder)-1,2):
            u=swap_log(ladder[j],ladder[j+1],scores[j],scores[j+1])
            trial[j]+=1
            if math.log1p(-rng.random())<=min(0,u):
                systems[j].swap(systems[j+1])
                labels[j],labels[j+1]=labels[j+1],labels[j]
                scores[j],scores[j+1]=scores[j+1],scores[j]
                okay[j]+=1
        cold=labels[-1];hot_id=labels[0]
        if i==burn:
            last_stage[:]=0
            last_stage[cold]=1
        if stages[hot_id]==1:
            stages[hot_id]=2
        if stages[cold]==2:
            trips+=1
        stages[cold]=1
        if i>=burn:
            if last_stage[hot_id]==1:
                last_stage[hot_id]=2
                visits_hot_after_burn+=1
            if last_stage[cold]==2:
                trips_after_burn+=1
            last_stage[cold]=1
        if i>=burn and (i-burn)%thin==0:
            w=np.asarray(systems[-1].zero_modes(WIDTH),dtype=float)
            if w.shape!=(shape[0],3):
                raise RuntimeError("native wall array does not span the declared time period")
            a=w@V
            om=w[:,None,:]
            M+=np.mean(om,axis=0)
            Raw+=raw_pairs(om,LAGS)
            ts.append(float(a.mean()))
            a=a-how_center
            z0=float(np.mean(a*a))
            zt=float(np.mean(a*np.roll(a,-LAGS[1])))
            track.append([scores[-1]/(6*math.prod(shape)),z0,zt,Q*z0-zt])
            times.append(i)
    assert len(ts)==kept
    return M/kept,Raw/kept,ts,track,trips,trips_after_burn,visits_hot_after_burn,okay,trial,times


def one_batch(out,name,ladder,seed,n,burn,keep,thin,pilot_center,jobs,*,phase,shape=SHAPE):
    roots=np.random.SeedSequence(seed).spawn(n)
    pars=[(ladder,int(s.generate_state(1,dtype=np.uint64)[0]),j%2==0,burn,keep,thin,pilot_center,shape)
          for j,s in enumerate(roots)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        ret=list(pool.map(coherent_chain,pars))
    means=np.stack([v[0] for v in ret]);raw=np.stack([v[1] for v in ret])
    wall=np.stack([v[2] for v in ret]);tracked=np.stack([v[3] for v in ret])
    put_names=("action","lag_zero","lagged_pairing","contrast")
    diags={k:rhat_split(tracked[:,:,j]) for j,k in enumerate(put_names)}
    diags["wall_mean"]=rhat_split(wall)
    ratio_reps=[]
    for j in range(n):
        g=center(np.delete(means,j,0),np.delete(raw,j,0))[:,0]
        a,b=np.einsum("i,kij,j->k",V,g,V).real[:2]
        ratio_reps.append(float(b/a) if a>0 else None)
    ratio_se=None
    if all(x is not None for x in ratio_reps):
        r=np.asarray(ratio_reps)
        ratio_se=float(np.sqrt((n-1)/n*np.sum((r-r.mean())**2)))
    ans=audit_fixed(means,raw,0,V,Q,len(LAGS)-3,["hot" if p[2] else "cold" for p in pars])
    flags=[k for k,v in diags.items() if v is None or v>1.05]
    rr=[v[5] for v in ret]
    if sum(x>0 for x in rr)<math.ceil(n/2):
        flags.append("less than half the chains had post-warmup round trips")
    init=ans["initialization_split"]["relative_to_reference_rms"]
    if init is None or init>.5:
        flags.append("initialization split")
    if ans["ratio"] is None or ratio_se is None or ratio_se>.05:
        flags.append("contrast ratio too imprecise")
    edge_accepted=np.sum([v[7] for v in ret],axis=0)
    edge_attempted=np.sum([v[8] for v in ret],axis=0)
    mid=keep//2
    # Standardized descriptive drift on the three components of the
    # directly measured per-configuration, pilot-centered contrast.
    drifts={}
    for j,k in enumerate(put_names[1:],start=1):
        r=tracked[:,:,j]
        scale=r.std()
        drifts[k]=float(abs(r[:,:mid].mean()-r[:,mid:].mean())/scale) if scale>0 else None
        if drifts[k] is None or drifts[k]>.20:
            flags.append("early/late drift of "+k)
    result={"name":name,"phase":phase,"target_beta":ladder[-1],"ladder":ladder,
            "shape":shape,"seed_ids":[p[1] for p in pars],"chains":n,"burn":burn,"keep":keep,"thin":thin,
            "wall_center_frozen_from_pilot":pilot_center,"observed_wall_mean":float(wall.mean()),
            "physical_extents":[d/4 for d in shape],"physical_spacing":.25,"physical_lag":.5,"physical_loop_side":1,
            "diagnostic_gate":"pass" if not flags else "ungraded","failed_gates":flags,
            "split_rank_folded_rhat":diags,"lagged_early_late_shift_in_sd":drifts,
            "post_warmup_replica_roundtrips":rr,"all_replica_roundtrips":[v[4] for v in ret],
            "post_warmup_low_temperature_hits_after_starting_at_target":[v[6] for v in ret],
            "swap_acceptance":(edge_accepted/edge_attempted).tolist(),
            "holdout":ans,"ratio_jackknife_se":ratio_se,
            "program_site_sweeps":int(n*(burn+keep*thin)*math.prod(shape)*len(ladder)),
            "scope":"finite periodic Wilson estimate only; all errors are empirical"}
    resume_safe_write(out,name+".json",result)
    print(name,result["diagnostic_gate"],ans["ratio"],"min swap",min(result["swap_acceptance"]),
          "roundtrips",rr,"Rhat contrast",diags["contrast"],flush=True)
    return result


def go(args):
    from fast_su2 import build_backend
    build_backend()
    args.out.mkdir(parents=True,exist_ok=False)
    shape=(32 if args.period_double else 16, *(args.spatial_sites,)*3)
    seeds=[114573,114677,171921,171923]
    if args.period_double: seeds=[s+800000 for s in seeds]
    if args.spatial_sites!=8: seeds=[s+100000*args.spatial_sites for s in seeds]
    if args.ladder=="dense":seeds=[s+9000000 for s in seeds]
    candidates=({k:LADDERS[k] for k in ("narrow","wider")} if args.ladder is None else {args.ladder:LADDERS[args.ladder]})
    manifest={"geometry":shape,"kappa_cutoff":Q,"ladder_candidates":candidates,
              "pilot":[args.pilot_burn,args.pilot_keep,3],"holdout":[args.burn,args.keep,args.chains,args.thin],
              "seeds":seeds,"original_direction":V.tolist()}
    manifest["manifest_sha256"]=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    resume_safe_write(args.out,"manifest.json",manifest)
    pilots=[one_batch(args.out,"pilot-"+k,ladder,seed,3,args.pilot_burn,args.pilot_keep,1,0,args.jobs,phase="pilot",shape=shape)
            for (k,ladder),seed in zip(candidates.items(),manifest["seeds"][:2])]
    # Target stays fixed. Only pilot transport telemetry chooses a ladder.
    best=max(pilots,key=lambda r:(sum(r["all_replica_roundtrips"]),min(r["swap_acceptance"])))
    ladder=tuple(best["ladder"]);mu=best["observed_wall_mean"]
    if getattr(args,"pilot_only",False):
        result={"fine_gate":"pilot only","chosen_ladder":best["name"],
                "total_site_sweeps":sum(r["program_site_sweeps"] for r in pilots)}
        resume_safe_write(args.out,"summary.json",result)
        print(json.dumps(result,indent=2),flush=True)
        return
    holds=[]
    for j,seed in zip(("A","B"),manifest["seeds"][2:]):
        if holds and getattr(args,"stop_on_failed_holdout",False) and holds[0]["diagnostic_gate"]!="pass":
            break
        holds.append(one_batch(args.out,f"holdout-{j}",ladder,seed,args.chains,args.burn,args.keep,
                               args.thin,mu,args.jobs,phase="holdout",shape=shape))
    if any(tuple(r["shape"])!=shape for r in pilots+holds):
        raise RuntimeError("pilot or holdout geometry differs from frozen manifest")
    comparable=len(holds)==2 and all(r["diagnostic_gate"]=="pass" for r in holds)
    margin=None
    if comparable:
        a,b=holds
        margin=abs(a["holdout"]["ratio"]-b["holdout"]["ratio"])+2*math.hypot(a["ratio_jackknife_se"],b["ratio_jackknife_se"])
        comparable=margin<=.12
    result={"fine_gate":"diagnostic agreement" if comparable else "ungraded",
            "independent_holdouts_completed":len(holds),"two_restart_precision_guard":margin,"fixed_tolerance":.12,
            "chosen_ladder":best["name"],"remaining":"No certified vacuum, physical scale match, continuum or mass-gap result.",
            "total_site_sweeps":sum(r["program_site_sweeps"] for r in pilots+holds)}
    resume_safe_write(args.out,"summary.json",result)
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--pilot-burn",type=int,default=36)
    p.add_argument("--pilot-keep",type=int,default=72)
    p.add_argument("--burn",type=int,default=180)
    p.add_argument("--keep",type=int,default=128)
    p.add_argument("--thin",type=int,default=2)
    p.add_argument("--chains",type=int,default=6)
    p.add_argument("--period-double",action="store_true")
    p.add_argument("--pilot-only",action="store_true")
    p.add_argument("--stop-on-failed-holdout",action="store_true")
    p.add_argument("--spatial-sites",type=int,choices=(8,10,12),default=8)
    p.add_argument("--ladder",choices=tuple(LADDERS),help="use one fixed ladder, no pilot-based selection")
    p.add_argument("--jobs",type=int,default=6)
    a=p.parse_args()
    if (not 4<=a.chains<=24 or a.chains%2 or not 1<=a.jobs<=16 or not 1<=a.thin<=16
            or min(a.keep,a.pilot_keep)<8 or not 0<=min(a.burn,a.pilot_burn)
            or max(a.burn+a.thin*a.keep,a.pilot_burn+a.pilot_keep)>10000):
        p.error("invalid run budget")
    go(a)
