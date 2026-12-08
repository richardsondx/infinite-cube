"""Matched physical-loop Gram audit on finite Wilson grids, with a frozen holdout direction."""
from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

from loop_words import LoopWord, inverse_path
from word_study import centered_matrix_mean, run_word_study

AXES = {"x": 2, "y": 3, "z": 4}
PHYSICAL_LAG_KEYS = ("equal_time", "reference", "later")


def quantity(value, name, *, zero=False):
    try:
        if isinstance(value, bool):
            raise ValueError
        q = Fraction(str(value))
        number = float(q)
        if not math.isfinite(number) or q < 0 or (not zero and number <= 0):
            raise ValueError
    except (ValueError, TypeError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError(f"{name} must be a {'nonnegative' if zero else 'positive'} finite quantity") from exc
    return q


def cells(value, spacing, label):
    n = value / spacing
    if n.denominator != 1:
        raise ValueError(f"{label} is not an exact multiple of spacing {spacing}")
    return n.numerator


def vector(value, length, name, *, zero=False):
    if not isinstance(value, (list, tuple)) or len(value) != length:
        raise ValueError(f"{name} needs {length} entries")
    return tuple(quantity(v, name, zero=zero) for v in value)


def validate_keys(obj, allowed, required=(), *, label):
    if not isinstance(obj, dict) or set(obj).difference(allowed) or set(required).difference(obj):
        raise ValueError(f"missing or unrecognized fields in {label}")


def integer(value, label, minimum, maximum):
    if type(value) is not int or not minimum <= value <= maximum:
        raise ValueError(f"{label} must be an integer in [{minimum}, {maximum}]")
    return value


def plan_study(cfg):
    validate_keys(cfg, {"group", "physical_extents", "origin", "tau", "prefilter",
                       "loops", "products", "grids", "sampling", "q", "error_multiplier"},
                  {"physical_extents", "tau", "loops", "grids"}, label="manifest")
    group = cfg.get("group", "SU2")
    if group not in ("SU2", "SU3"):
        raise ValueError("group must be SU2 or SU3")
    lengths = vector(cfg["physical_extents"], 4, "physical_extents")
    origin = vector(cfg.get("origin", (0, 0, 0)), 3, "origin", zero=True)
    tau = quantity(cfg["tau"], "tau")
    pre = quantity(cfg.get("prefilter", 0), "prefilter", zero=True)
    lag_times = (Fraction(0), 2 * pre, 2 * pre + tau)
    if lag_times[-1] > lengths[0] / 2:
        raise ValueError("later lag cannot exceed half the temporal period")
    cap_q = float(quantity(cfg.get("q", "3/4"), "q"))
    if not cap_q < 1:
        raise ValueError("q must be in (0,1)")
    multiplier = float(quantity(cfg.get("error_multiplier", 2), "error_multiplier"))
    loops = cfg["loops"]
    products = cfg.get("products", {})
    if not isinstance(loops, dict) or not loops or not isinstance(products, dict) or len(loops)+len(products)>36:
        raise ValueError("give 1..36 total named loops/products")
    labels = list(loops) + list(products)
    if len(set(labels)) != len(labels) or any(not isinstance(k, str) or not k.strip() for k in labels):
        raise ValueError("loop and product names must be unique nonempty strings")
    geometry = {}
    for name, desc in loops.items():
        validate_keys(desc, {"plane","sides","offset"}, {"plane","sides"}, label=name)
        plane = desc["plane"]
        if not isinstance(plane, str) or len(plane)!=2 or plane[0]==plane[1] or any(c not in AXES for c in plane):
            raise ValueError(f"{name}: plane needs two distinct spatial axes, e.g. xy")
        sides = vector(desc["sides"], 2, f"{name} sides")
        offset = vector(desc.get("offset", (0, 0, 0)), 3, f"{name} offset", zero=True)
        geometry[name] = (plane, sides, offset)
    for name, factors in products.items():
        if not isinstance(factors, list) or not 2 <= len(factors) <= 8 or any(
                not isinstance(f,str) or f not in loops for f in factors):
            raise ValueError(f"{name}: products require 2..8 named loop factors")
    sample = cfg.get("sampling", {})
    validate_keys(sample, {"chains","sweeps","burn","thin","seed","step"}, label="sampling")
    chains=integer(sample.get("chains", 16), "chains", 8, 128)
    sweeps=integer(sample.get("sweeps", 32), "sweeps", 1, 100000)
    burn=integer(sample.get("burn", 16), "burn", 0, sweeps-1)
    thin=integer(sample.get("thin", 2), "thin", 1, sweeps)
    seed=integer(sample.get("seed", 47), "seed", 0, 2**64-1)
    step=float(quantity(sample.get("step", ".35"), "step"))
    if chains%4 or step>math.pi:
        raise ValueError("chains must be divisible by four and step <= pi")
    grids=cfg["grids"]
    if not isinstance(grids,list) or not 2<=len(grids)<=12:
        raise ValueError("give 2..12 grids in coarse-to-fine order")
    seeds = np.random.SeedSequence(seed).spawn(len(grids))
    descriptions=[]
    jobs=[]
    last=None
    cost=0
    for idx,(grid,seed_i) in enumerate(zip(grids,seeds)):
        validate_keys(grid, {"spacing","spacing_temporal","spacing_spatial","beta",
                             "beta_temporal","beta_spatial"}, label=f"grid {idx}")
        if ("spacing" in grid) == bool({"spacing_temporal","spacing_spatial"} & grid.keys()):
            raise ValueError("supply spacing or both directional spacings")
        dt=quantity(grid.get("spacing",grid.get("spacing_temporal")), "spacing_temporal")
        dx=quantity(grid.get("spacing",grid.get("spacing_spatial")), "spacing_spatial")
        if last and (dt>last[0] or dx>last[1] or (dt,dx)==last):
            raise ValueError("grid spacings must refine in coarse-to-fine order")
        last=(dt,dx)
        coupling={}
        if set(grid).intersection({"beta_temporal","beta_spatial"}):
            if "beta" in grid or not {"beta_temporal","beta_spatial"} <= grid.keys():
                raise ValueError("supply beta or both directional couplings")
            coupling={k:float(quantity(grid[k],k,zero=True)) for k in ("beta_temporal","beta_spatial")}
        elif "beta" in grid:
            coupling["beta"]=float(quantity(grid["beta"],"beta",zero=True))
        else:
            raise ValueError("each grid needs bare coupling(s)")
        shape=tuple(cells(l,h,"extent") for l,h in zip(lengths,(dt,dx,dx,dx)))
        if any(n<2 or n%2 for n in shape) or math.prod(shape)>65536:
            raise ValueError("each grid needs even extents >=2 and at most 65536 sites")
        cost+=math.prod(shape)*sweeps*chains
        if cost>12_000_000:
            raise ValueError("campaign exceeds twelve million total site-sweeps")
        lag_sites=tuple(cells(t,dt,"physical lag") for t in lag_times)
        cells(pre,dt,"prefilter")
        xyz=tuple(cells(x,dx,"origin") for x in origin)
        physical_paths={}
        grid_loops={}
        for k,(plane,sides,offset) in geometry.items():
            x,y=map(AXES.__getitem__,plane)
            side=tuple(cells(w,dx,f"{k} side") for w in sides)
            offsets=tuple(cells(o,dx,f"{k} offset") for o in offset)
            positions=list(offsets)
            positions[x-2]+=side[0]
            positions[y-2]+=side[1]
            if any(o+p>=n for o,p,n in zip(xyz,positions,shape[1:])):
                raise ValueError(f"{k} cannot fit without spatial wrapping")
            conn=tuple(d for d,n in enumerate(offsets,2) for _ in range(n))
            loop=(x,)*side[0]+(y,)*side[1]+(-x,)*side[0]+(-y,)*side[1]
            physical_paths[k]=conn+loop+inverse_path(conn)
            grid_loops[k]={"sides_cells":list(side),"offset_cells":list(offsets)}
        family=tuple(LoopWord((physical_paths[k],)) if k in loops else
                     LoopWord(tuple(physical_paths[f] for f in products[k])) for k in labels)
        local_seed=int(seed_i.generate_state(1,dtype=np.uint64)[0])
        descriptions.append({"shape":list(shape),"spacing_temporal":str(dt),"spacing_spatial":str(dx),
                             "time_lags_sites":list(lag_sites),"origin_cells":list(xyz),
                             "geometry":grid_loops,"seed":local_seed,**coupling})
        jobs.append(dict(group=group,shape=shape,spacing=float(dt),spacing_spatial=float(dx),
                         tau=float(tau),prefilter=float(pre),chains=chains,sweeps=sweeps,burn=burn,
                         thin=thin,step=step,seed=local_seed,family=family,family_names=tuple(labels),
                         spatial_origin=xyz,**coupling))
    plan={"schema":"matched-physical-wilson-gram/v1","group":group,
          "physical_extents":list(map(str,lengths)),"physical_lags":list(map(str,lag_times)),
          "physical_origin":list(map(str,origin)),"q":cap_q,"error_multiplier":multiplier,
          "loops":{k:{"plane":p,"sides":list(map(str,s)),"offset":list(map(str,o))}
                   for k,(p,s,o) in geometry.items()},
          "products":products,"grids":descriptions,"total_site_sweeps":cost,
          "sampling":{"chains_per_grid":chains,"training_chains_per_grid":chains//2,
                      "holdout_chains_per_grid":chains//2,"sweeps":sweeps,"burn":burn,"thin":thin,
                      "step":step,"root_seed":seed}}
    return plan,jobs


def audit_direction(records, coeff, q, multiplier):
    """Fixed-direction holdout only. Delete whole chains and recompute centering."""
    means=np.array([r["raw_mean"] for r in records])
    raw=np.array([r["raw_lag_matrices"] for r in records])
    if len(records)<3:
        raise ValueError("jackknife requires at least three independent holdout chains")
    def project(m,r):
        return np.einsum("i,kij,j->k",coeff,centered_matrix_mean(m,r),coeff)
    estimate=project(means,raw)
    pieces=np.stack([project(np.delete(means,i,axis=0),np.delete(raw,i,axis=0))
                     for i in range(len(records))])
    dif=pieces-pieces.mean(axis=0)
    cov=(len(dif)-1)/len(dif)*(dif.T@dif)
    radius=multiplier*np.sqrt(np.maximum(0,np.diag(cov)))
    lower,upper=estimate-radius,estimate+radius
    contrast=np.array([0,q,-1])
    m=float(contrast @ estimate)
    se=math.sqrt(max(0,float(contrast @ cov @ contrast)))
    interval=[m-multiplier*se,m+multiplier*se]
    ratio=None
    ratio_se=None
    if lower[1]>0:
        edges=[a/b for a in (lower[2],upper[2]) for b in (lower[1],upper[1])]
        ratio=[min(edges),max(edges)]
        gradient=np.array([0,-estimate[2]/estimate[1]**2,1/estimate[1]])
        ratio_se=math.sqrt(max(0,float(gradient @ cov @ gradient)))
    status="inconclusive"
    if se>0 and lower[1]>0:
        if interval[1]<0:
            status="empirical violation of q for this fixed direction"
        elif interval[0]>0:
            status="empirically consistent with q for this fixed direction only"
    return {"holdout_chains":len(records),"holdout_seed_ids":[r["seed"] for r in records],
            "point_pairings":dict(zip(PHYSICAL_LAG_KEYS,estimate.tolist())),
            "jackknife_covariance":cov.tolist(),"holdout_ratio":float(estimate[2]/estimate[1]) if ratio else None,
            "ratio_sensitivity_range":ratio,"ratio_delta_method_standard_error":ratio_se,
            "contrast_qG0_minus_Gtau":m,
            "contrast_jackknife_standard_error":se,"contrast_sensitivity_range":interval,
            "status":status}


def adjacent_refinement_checks(audits,multiplier):
    comparisons=[]
    for i,(coarse,fine) in enumerate(zip(audits,audits[1:])):
        result={"coarse_grid":i,"fine_grid":i+1,"ratio_change":None,
                "sensitivity_range":None,"status":"inconclusive: unresolved denominator"}
        if coarse["holdout_ratio"] is not None and fine["holdout_ratio"] is not None:
            change=fine["holdout_ratio"]-coarse["holdout_ratio"]
            se=math.hypot(coarse["ratio_delta_method_standard_error"],
                          fine["ratio_delta_method_standard_error"])
            result.update(ratio_change=change,
                          sensitivity_range=[change-multiplier*se,change+multiplier*se],
                          status="exploratory only; not a continuum extrapolation")
        comparisons.append(result)
    return comparisons


def run_study(cfg):
    plan,jobs=plan_study(cfg)
    outputs=[run_word_study(**job) for job in jobs]
    labels=outputs[0]["word_labels"]
    if any(o["word_labels"]!=labels or o["time_lags_sites"]!=g["time_lags_sites"]
           for o,g in zip(outputs,plan["grids"])):
        raise RuntimeError("runner drifted from the exact common family or lag plan")
    chain_ids=[r["seed"] for o in outputs for r in o["chain_records"]]
    if len(set(chain_ids))!=len(chain_ids):
        raise RuntimeError("duplicate seed across training/holdout grids")
    # Each grid's candidate is computed by word_study on its training half alone.
    # Select the largest training ratio, then freeze that common feature vector.
    candidates=[(w["train_max_generalized_rayleigh"],i,w["coefficients"])
                for i,o in enumerate(outputs) if "coefficients" in (w:=o["heldout_witness"])]
    common=None
    if candidates:
        score,source,c=max(candidates,key=lambda x:(x[0],-x[1]))
        c=np.asarray(c)
        audits=[audit_direction(o["chain_records"][len(o["chain_records"])//2:],
                                c,plan["q"],plan["error_multiplier"]) for o in outputs]
        common={"source_grid":source,"source_train_ratio":score,
                "coefficients":dict(zip(labels,c.tolist())),"by_grid":audits,
                "adjacent_refinement":adjacent_refinement_checks(audits,plan["error_multiplier"])}
    return {"plan":plan,"feature_labels":labels,"grids":outputs,"frozen_common_direction":common,
            "uncertainty":"Descriptive whole-chain delete-one jackknife sensitivity only. No coverage guarantee, no bound on equilibration or finite temporal period, no systematic continuum or volume error.",
            "verdict":"Finite periodic empirical audit only. Not a mass-gap certificate; no certification of a common bound on a dense continuum family."}


def add_arguments(parser):
    parser.add_argument("manifest",type=Path)
    parser.add_argument("--plan-only",action="store_true")
    parser.add_argument("--out",type=Path)


def run_from_args(args):
    cfg=json.loads(args.manifest.read_text(),parse_float=Decimal)
    result=plan_study(cfg)[0] if args.plan_only else run_study(cfg)
    if args.out:
        args.out.parent.mkdir(parents=True,exist_ok=True)
        # Do not publish a half-written study if interrupted.
        tmp=args.out.with_name(args.out.name+".tmp")
        tmp.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        tmp.replace(args.out)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    add_arguments(p)
    try:
        print(json.dumps(run_from_args(p.parse_args()),indent=2,allow_nan=False))
    except (ValueError, OSError) as exc:
        p.error(str(exc))
