"""Nested Monte Carlo for collective block-update variance in periodic 4D Wilson SU(2)."""
from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
import json
import math
import sys
from pathlib import Path

import numpy as np

from wilson4d import dagger, haar_su
from su2_heatbath import SU2Heatbath, quaternion, su2

KIND = "wilson-interface-empirical-v1"
PROTOCOL = "independent-start-nested-masked-wilson-gibbs-v1"
LABELS = ["left_loop", "right_loop", "loop_product"]


def geometry(shape, block, width, include_micro=False):
    """Return two seam-straddling square words and the actual outgoing-link block masks."""
    shape, block = tuple(shape), tuple(block)
    if len(shape) != 4 or len(block) != 4 or any(
        n < 2 or n % 2 or b < 1 or n % b for n, b in zip(shape, block)
    ):
        raise ValueError("even four-dimensional extents, tiled exactly by positive blocks, required")
    if shape[1] < 2 * block[1] or shape[1] < 4 or not 1 <= width <= block[1] or 2 * width >= shape[1] or width >= shape[2]:
        raise ValueError("requires two distinct adjacent squares at an x seam without wrapping")
    if include_micro and width == 1:
        raise ValueError("microscopic marks would duplicate the physical pair at width one")

    def word(start, w):
        current = list(start)
        path = []
        for axis, sign in [(1, 1)] * w + [(2, 1)] * w + [(1, -1)] * w + [(2, -1)] * w:
            if sign < 0:
                current[axis] = (current[axis] - 1) % shape[axis]
            path.append((tuple(current) + (axis,), sign))
            if sign > 0:
                current[axis] = (current[axis] + 1) % shape[axis]
        if current != list(start):
            raise ValueError("path not closed")
        return path

    def pair(w):
        return [word((0, block[1]-w, 0, 0), w), word((0, block[1], 0, 0), w)]

    words = pair(width) + (pair(1) if include_micro else [])
    support_l, support_r = ({key for key, _ in w} for w in words[:2])
    if len(support_l & support_r) != width:
        raise ValueError("marks do not share exactly one side")
    owners = sorted({tuple(x // b for x, b in zip(key, block)) for w in words for key, _ in w})
    if len(owners) < 2:
        raise ValueError("support must touch different blocks")
    boxes = []
    for owner in owners:
        mask = np.zeros(shape, dtype=bool)
        mask[tuple(slice(i*b, (i+1)*b) for i, b in zip(owner, block))] = True
        boxes.append(mask)
    return words, owners, boxes


def features(links, words):
    traces = []
    for word in words:
        matrix = np.eye(2, dtype=complex)
        for key, sign in word:
            u = links[key]
            matrix = matrix @ (u if sign > 0 else dagger(u))
        traces.append(matrix.trace().real / 2)
    a, b = traces[:2]
    return np.array([a,b,a*b] + (traces[2:]+[traces[2]*traces[3]] if len(traces) == 4 else []))


def masked_sweep(lattice, mask, reverse=False):
    # Same link heat bath as SU2Heatbath.sweep(), restricted to frozen pins.
    for mu in (range(3,-1,-1) if reverse else range(4)):
        links = lattice.links[...,mu,:,:]
        for parity in (lattice._parities[::-1] if reverse else lattice._parities):
            sel = mask & parity
            if not sel.any():
                continue
            staple = lattice.staple(mu, weighted=True)[sel]
            tilt = np.sqrt(np.sum(np.abs(staple)**2,axis=(1,2))/2)
            normal = np.broadcast_to(np.eye(2,dtype=complex),staple.shape).copy()
            np.divide(staple,tilt[:,None,None],out=normal,where=tilt[:,None,None]>0)
            links[sel] = su2(quaternion(lattice.rng,tilt)) @ dagger(normal)


def paired_matrix(inner, original, mask, words, sweeps, replica_seeds):
    vals = []
    for seed in replica_seeds:
        inner.rng = np.random.default_rng(seed)
        inner.links[:] = original
        count = int(mask.sum())
        inner.links[mask] = haar_su(inner.rng, 4 * count, 2).reshape(count,4,2,2)
        for _ in range(sweeps if inner.beta else 0):
            masked_sweep(inner, mask)
        vals.append(features(inner.links, words))
    d = vals[0]-vals[1]
    return np.outer(d,d)/2


def capture(*, shape, block, width, spacing, beta, seed, samples, burn, thin, inner_sweeps, include_micro=False):
    from interface_gram import diagnose

    spacing = Fraction(str(spacing))
    if spacing <= 0 or not 6 <= samples <= 256 or min(burn,thin,inner_sweeps) < 1 or not math.isfinite(beta) or beta < 0:
        raise ValueError("invalid spacing, coupling, or sample/sweep counts")
    words, owners, boxes = geometry(shape,block,width,include_micro)
    volume = math.prod(shape)
    if volume*(burn+samples*thin+2*samples*(len(boxes)+1)*inner_sweeps)*2 > 30_000_000:
        raise ValueError("pilot work cap exceeded")
    both = np.logical_or.reduce(boxes)
    registr = LABELS + (["micro_left","micro_right","micro_product"] if include_micro else [])
    streams = np.random.SeedSequence(seed).spawn(2)
    fits = []
    for stream, hot in zip(streams, [True,False]):
        os, ins = stream.spawn(2)
        lat = SU2Heatbath("SU2",tuple(shape),beta,seed=os,hot=hot)
        inner = SU2Heatbath("SU2",tuple(shape),beta)
        for _ in range(burn):
            lat.sweep()
        gs, ds = [], []
        for _ in range(samples):
            for _ in range(thin):
                lat.sweep()
            seeds = ins.spawn(2*(len(boxes)+1))
            gs.append(paired_matrix(inner,lat.links,both,words,inner_sweeps,seeds[:2]))
            ds.append(sum(paired_matrix(inner,lat.links,b,words,inner_sweeps,seeds[2+2*i:4+2*i])
                          for i,b in enumerate(boxes)))
        fits.append((np.array(gs),np.array(ds)))
    G,D = (np.mean(a,axis=0) for a in fits[1])
    analysis = diagnose(*(np.mean(a,axis=0) for a in fits[0]),coarse=2)
    c = analysis.get("candidate")
    if c is not None:
        c = np.asarray(c)
        den = float(c @ G @ c)
        num = float(c @ D @ c)
        analysis["holdout"] = {"ratio":num/den if den>1e-14 else None,"G_norm_squared":den,
            "D":num,"holdout_seed_distinct":True}
    return {"kind":KIND,"geometry":{"shape":list(shape),"block":list(block),"width":width,
            "spacing":str(spacing),"window_block_owners":owners},
            "beta":beta,"seed":seed,"registry":registr,"measurement":PROTOCOL,
            "conditioning":"periodic-boundary-averaged-outgoing-link-boxes",
            "G":G.tolist(),"D":D.tolist(),"analysis":analysis,
            "sampling":{"outer_starts":["hot discovery","cold holdout"],"outer_samples_each":samples,
                        "burn":burn,"thin":thin,"inner_sweeps_per_replica":inner_sweeps,
                        "exact_inner_refresh":beta==0,"outer_equilibration_certified":False,
                        "conditional_equilibration_certified":beta==0,"error_enclosures":False},
            "scope":"Finite empirical diagnostic only, not a Wilson inequality certificate or a mass-gap test."}


def cli(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["stationary"]:
        from stationary_interface import cli as stationary_cli
        return stationary_cli(argv[1:])
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="cmd",required=True)
    sub.add_parser("stationary",help="audit stationary heat-bath energy and regression bounds")
    sim=sub.add_parser("capture")
    for field,default in (("shape",(2,4,2,2)),("block",(2,2,2,2))):
        sim.add_argument("--"+field,nargs=4,type=int,default=default)
    for field,default in [("width",1),("seed",37),("samples",20),("burn",20),("thin",2),("inner-sweeps",12)]:
        sim.add_argument("--"+field,type=int,default=default)
    sim.add_argument("--spacing",default="1")
    sim.add_argument("--beta",type=float,default=2)
    sim.add_argument("--include-micro",action="store_true")
    sim.add_argument("--out",type=Path)
    cmp=sub.add_parser("ladder")
    cmp.add_argument("mode",choices=("refinement","volume"))
    cmp.add_argument("records",nargs="+",type=Path)
    cert=sub.add_parser("certify")
    cert.add_argument("packet",type=Path)
    cert.add_argument("--eta",default="1/10")
    omitted=sub.add_parser("combine")
    omitted.add_argument("packet",type=Path)
    omitted.add_argument("--eta",default="1/10")
    args=p.parse_args(argv)
    try:
        if args.cmd=="capture":
            kw=vars(args).copy(); kw.pop("cmd"); out=kw.pop("out")
            result=capture(**kw)
        elif args.cmd=="ladder":
            from interface_ladder import compare
            out=None
            result=compare([json.loads(path.read_text()) for path in args.records],args.mode)
        else:
            from interface_gram import certify, combine
            out=None
            fn=certify if args.cmd=="certify" else combine
            result=fn(json.loads(args.packet.read_text(),parse_float=Decimal),args.eta)
        data=json.dumps(result,indent=2,allow_nan=False)+"\n"
        if out:
            out.write_text(data)
        else:
            print(data,end="")
    except (ValueError, OSError, ArithmeticError) as exc:
        p.error(str(exc))
    return 0


if __name__=="__main__":
    raise SystemExit(cli())
