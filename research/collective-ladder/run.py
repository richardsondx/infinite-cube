"""Predeclared coarse restart gate, then same-geometry refinements if it clears."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse,json,math,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata
from collective_study import audit_fixed,raw_pairs,square_fields,modes
from su2_heatbath import SU2Heatbath
from spectral_ledger import finite_twins

V=np.array([.8008507130576127,.4735327814340093,.3666126570407575])
V/=np.linalg.norm(V)
Q=.75
BATCHES={
  "coarse-A":(820301,(8,4,4,4),2.2,2,1),
  "coarse-B":(820302,(8,4,4,4),2.2,2,1),
  "fine-A":(820401,(16,8,8,8),2.46,4,2),
  "fine-B":(820402,(16,8,8,8),2.46,4,2),
}


def chain(job):
    seed,hot,shape,beta,width,lag,burn,retain,thin,temper=job
    w=SU2Heatbath("SU2",shape,beta,seed,hot=hot)
    m=np.zeros((1,3),complex);R=np.zeros((5,1,3,3),complex)
    scale=math.sqrt(512/math.prod(shape))
    temps=tuple(beta-scale*d for d in (.32,.24,.17,.11,.055,0)) if temper else (beta,)
    ws=([SU2Heatbath("SU2",shape,t,int(child.generate_state(1,dtype=np.uint64)[0]),hot=hot)
         for t,child in zip(temps[:-1],np.random.SeedSequence(seed).spawn(len(temps)-1))]
        if temper else [])
    ws.append(w)
    ts=[];action=[];raw_contrast=[]
    swap_rng=np.random.default_rng(np.random.SeedSequence([seed,81]))
    swaps=np.zeros(len(ws)-1,dtype=int)
    tries=np.zeros_like(swaps)
    replica=list(range(len(ws)))
    stages=[0]*len(ws)
    stages[-1]=1
    trips=0
    for i in range(burn+retain*thin):
        for r in ws:r.sweep()
        if temper:
            scores=[6*r.volume*r.measurements()["mean_plaquette_retr_over_n"] for r in ws]
            for k in range(i%2,len(ws)-1,2):
                tries[k]+=1
                loga=(temps[k+1]-temps[k])*(scores[k]-scores[k+1])
                if math.log1p(-swap_rng.random())<=min(0,loga):
                    ws[k].links,ws[k+1].links=ws[k+1].links,ws[k].links
                    swaps[k]+=1
                    replica[k],replica[k+1]=replica[k+1],replica[k]
            cold=replica[-1];hot_id=replica[0]
            if stages[hot_id]==1:stages[hot_id]=2
            if stages[cold]==2:trips+=1
            stages[cold]=1
        if i>=burn and (i-burn)%thin==0:
            f=square_fields(w.links,width)
            a=modes(f,[(0,0,0)],width)
            u=a.mean(axis=0)
            ts.append(float((u@V).real.item()))
            action.append(w.measurements()["mean_plaquette_retr_over_n"])
            m+=u
            blocks=raw_pairs(a,[j*lag for j in range(5)])
            R+=blocks
            raw_projected=np.einsum("i,kij,j->k",V,blocks[:,0],V).real
            raw_contrast.append(float(Q*raw_projected[0]-raw_projected[1]))
    return m/retain,R/retain,ts,action,swaps.tolist(),tries.tolist(),raw_contrast,trips


def rhat_chain(x):
    n=x.shape[1]//2
    a=np.concatenate((x[:,:n],x[:,-n:]),axis=0)
    def norm_rhat(r):
        z=ndtri((rankdata(r.ravel())-3/8)/(r.size+1/4)).reshape(r.shape)
        W=np.mean(np.var(z,axis=1,ddof=1))
        if W<=0:return None
        return math.sqrt((n-1)/n+np.var(z.mean(axis=1),ddof=1)/W)
    a0=norm_rhat(a)
    a1=norm_rhat(np.abs(a-np.median(a)))
    return max(a0,a1) if a0 is not None and a1 is not None else None


def campaign(name,out,burn,retain,chains,thin,jobs,temper=False):
    cfg=BATCHES[name]
    base,shape,beta,width,lag=cfg
    j=[(int(s.generate_state(1,dtype=np.uint64)[0]),c%2==0,
         shape,beta,width,lag,burn,retain,thin,temper)
       for c,s in enumerate(np.random.SeedSequence(base+100*burn+(300000 if temper else 0)).spawn(chains))]
    with ProcessPoolExecutor(max_workers=jobs) as p:
        v=list(p.map(chain,j))
    means=np.stack([x[0] for x in v]);raw=np.stack([x[1] for x in v])
    ts=np.stack([x[2] for x in v]);act=np.stack([x[3] for x in v]);contrast=np.stack([x[6] for x in v])
    init=["hot" if z[1] else "cold" for z in j]
    audit=audit_fixed(means,raw,0,V,Q,2,init)
    p0,p1=audit["equal_time_reference"],audit["later_pairing"]
    # Error estimate for the ratio is descriptive, as are all diagnostic gates.
    ratio_jk=[]
    from collective_study import center
    for i in range(chains):
        mats=center(np.delete(means,i,0),np.delete(raw,i,0))[:,0]
        x0,x1=np.einsum('i,kij,j->k',V,mats,V).real[:2]
        ratio_jk.append(float(x1/x0) if x0>0 else None)
    ratio_se=None
    if all(x is not None for x in ratio_jk):
        a=np.asarray(ratio_jk);ratio_se=float(np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean())**2)))
    diagnostics={"rank_folded_split_Rhat_wall":rhat_chain(ts),
                 "rank_folded_split_Rhat_action":rhat_chain(act),
                 "raw_contrast_Rhat_diagnostic_only":rhat_chain(contrast),
                 "late_minus_early_in_reference_rms":float(abs(ts[:,:retain//2].mean()-ts[:,retain//2:].mean())/math.sqrt(p0)) if p0>0 else None,
                 "ratio_jackknife_se":ratio_se}
    reasons=[]
    for key in ("rank_folded_split_Rhat_wall","rank_folded_split_Rhat_action"):
        if diagnostics[key] is None or diagnostics[key]>1.05: reasons.append(key)
    z=diagnostics["late_minus_early_in_reference_rms"]
    if z is None or z>.5: reasons.append("large early/late shift")
    z=audit["initialization_split"]["relative_to_reference_rms"]
    if z is None or z>.5: reasons.append("large hot/cold shift")
    if audit["ratio"] is None or ratio_se is None: reasons.append("ratio unresolved")
    row={"batch":name,"sampler":"parallel-tempering SU2 heatbath" if temper else "SU2 heatbath","grid":list(shape),"beta":beta,"spacings":[str(1/width)]*4,
         "physical_extents":[4,2,2,2],"physical_loop_side":1,"physical_tau":.5,
         "frozen_coefficients":V.tolist(),"burn":burn,"retained_per_chain":retain,"thin":thin,
         "chains":chains,"seed_ids":[x[0] for x in j],
         "total_site_sweeps":math.prod(shape)*chains*(burn+retain*thin),
         "diagnostics":diagnostics,"holdout":audit,"diagnostic_gate":"pass" if not reasons else "ungraded","reasons":reasons}
    if temper:
        row["swap_acceptance_by_edge"]=(np.sum([p[4] for p in v],axis=0)/np.sum([p[5] for p in v],axis=0)).tolist()
        row["replica_round_trips_by_chain"]=[p[7] for p in v]
        row["total_site_sweeps"]*=6
    (out/f"{name}-{burn}.json").write_text(json.dumps(row,indent=2,allow_nan=False)+"\n")
    print(name,row["diagnostic_gate"],audit["ratio"],diagnostics,audit["initialization_split"]["relative_to_reference_rms"],flush=True)
    return row


def pair_gate(x,y):
    if any(a["diagnostic_gate"]!="pass" for a in (x,y)):return False,None
    d=abs(x["holdout"]["ratio"]-y["holdout"]["ratio"])
    se=math.hypot(x["diagnostics"]["ratio_jackknife_se"],y["diagnostics"]["ratio_jackknife_se"])
    return d<=max(.07,2*se),d


def main():
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--coarse-burns",nargs="+",type=int,default=[128,384])
    p.add_argument("--coarse-retain",type=int,default=48)
    p.add_argument("--coarse-chains",type=int,default=12)
    p.add_argument("--fine-burn",type=int,default=160)
    p.add_argument("--fine-retain",type=int,default=48)
    p.add_argument("--fine-chains",type=int,default=12)
    p.add_argument("--thin",type=int,default=3)
    p.add_argument("--temper-coarse",action="store_true")
    p.add_argument("--temper-fine",action="store_true")
    p.add_argument("--fine-scout",action="store_true",help="run one fine diagnostic even when no graded anchor exists")
    p.add_argument("--fine-scout-only",action="store_true",help="do not await other exploratory batches")
    arg=p.parse_args()
    if (not 1<=arg.jobs<=16 or not 1<=arg.thin<=16 or
        any(n<4 or n>128 or n%2 for n in (arg.coarse_chains,arg.fine_chains)) or
        any(n<8 or n>4096 for n in (arg.coarse_retain,arg.fine_retain)) or
        any(n<0 or n>100000 for n in [*arg.coarse_burns,arg.fine_burn])):
        p.error("require sane positive job, even chain, sample, burn and thinning budgets")
    out=arg.out;out.mkdir(parents=True,exist_ok=True)
    # Exact finite-depth ambiguity gate first: a short ladder cannot prove the gap.
    exact=finite_twins(12); assert exact["matching_exact"] and exact["gapless_radius"]=="1"
    if arg.fine_scout_only:
        campaign("fine-A",out,arg.fine_burn,arg.fine_retain,arg.fine_chains,arg.thin,arg.jobs,arg.temper_fine)
        (out/"summary.json").write_text(json.dumps(
            {"refinement_gate":"ungraded geometry scout only: no coarse comparison was attempted"},
            indent=2)+"\n")
        return
    attempts=[]
    # One predeclared escalation, only after independent restart gate fails.
    for burn in arg.coarse_burns:
        x,y=[campaign(n,out,burn,arg.coarse_retain,arg.coarse_chains,arg.thin,arg.jobs,arg.temper_coarse) for n in ("coarse-A","coarse-B")]
        pair,d=pair_gate(x,y);attempts.append((x,y,pair,d))
        if pair:break
    result={"coarse_gate":"pass" if pair else "ungraded","coarse_pair_difference":d,
            "coarse_batches":[v["batch"]+"-"+str(v["burn"]) for m in attempts for v in m[:2]],
            "coarse_repeated_burn":len(attempts)>1,"refinement_gate":"not run: no comparable coarse anchor",
            "notes":"Heuristic equilibration gates, not certified mixing. Bare beta labels do not establish constant interacting physics. Finite periodic samples cannot decide Clay."}
    if pair:
        a,b=[campaign(n,out,arg.fine_burn,arg.fine_retain,arg.fine_chains,arg.thin,arg.jobs,arg.temper_fine) for n in ("fine-A","fine-B")]
        fine,d2=pair_gate(a,b)
        result.update(refinement_gate="diagnostically usable" if fine else "ungraded fine restart",
                      fine_batches=[f"fine-A-{arg.fine_burn}",f"fine-B-{arg.fine_burn}"],fine_pair_difference=d2)
        if fine:
            l=[v["holdout"]["ratio"] for v in (x,y,a,b)]
            result["nominal_fine_minus_coarse_ratio"]=(l[2]+l[3]-l[0]-l[1])/2
    if not pair and arg.fine_scout:
        campaign("fine-A",out,arg.fine_burn,arg.fine_retain,arg.fine_chains,arg.thin,arg.jobs,arg.temper_fine)
        result["refinement_gate"]="ungraded fine scout only: no comparable coarse anchor"
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    main()
