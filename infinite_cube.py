#!/usr/bin/env python3
"""Infinite Cube: model controls, Wilson diagnostics, restartable experiments."""

import argparse
import csv
import hashlib
import importlib
import itertools
import json
import math
from pathlib import Path
import sqlite3
import sys
import time

METHOD = "infinite-cube-campaign-v1"
HERE = Path(__file__).resolve().parent
MAX_COMBINATIONS = 100_000

def canonical(x):
    return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)

def digest(x):
    return hashlib.sha256(canonical(x).encode()).hexdigest()

def read_portable_report(x):
    # Converting explicit NumPy scalars/arrays only, not untyped arbitrary objects.
    if hasattr(x,"tolist"):
        return read_portable_report(x.tolist())
    if isinstance(x,dict):
        return {str(k):read_portable_report(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):
        return [read_portable_report(v) for v in x]
    if isinstance(x,float) and not math.isfinite(x):
        return None
    return x

def current_engine_version():
    files=('infinite_cube.py','wilson_study.py','wilson4d.py')
    return digest({f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in files})

def plan(manifest):
    if not isinstance(manifest,dict) or set(manifest)-{'base','grid','cases','seed','max_jobs','question'}:
        raise ValueError("Expected a manifest object with base, seed, question, and either grid or cases.")
    base=manifest.get('base',{})
    grid=manifest.get('grid',{})
    cases=manifest.get('cases')
    salt=manifest.get('seed',1729)
    if not isinstance(base,dict) or not isinstance(grid,dict) or (grid and cases is not None):
        raise ValueError("base and grid must be objects; grid and explicit cases are alternatives.")
    if set(base)&{'seed'} or 'seed' in grid:
        raise ValueError("Use the manifest's root seed; per-job seeds are assigned automatically.")
    if not isinstance(salt,int) or salt<0:
        raise ValueError("seed must be a nonnegative integer")
    limit=manifest.get('max_jobs',MAX_COMBINATIONS)
    if not isinstance(limit,int) or not 1<=limit<=MAX_COMBINATIONS:
        raise ValueError("max_jobs must be in [1, 100000]")
    if grid:
        for k,v in grid.items():
            if not isinstance(v,list) or not v:
                raise ValueError(f"parameter {k!r} must have a nonempty list")
        if math.prod(len(v) for v in grid.values())>limit:
            raise ValueError("Grid exceeds max_jobs; narrow the grid or explicitly raise the cap.")
        keys=sorted(grid)
        cases=[dict(zip(keys,vals)) for vals in itertools.product(*(grid[k] for k in keys))]
    if cases is None: cases=[{}]
    if not isinstance(cases,list) or not 1<=len(cases)<=limit:
        raise ValueError("Explicit cases must be a list within max_jobs.")
    pending={}
    for override in cases:
        if not isinstance(override,dict) or 'seed' in override:
            raise ValueError("Each case must be an object without a seed.")
        params={**base,**override}
        key=digest([METHOD,salt,params])
        params['seed']=int(key[:8],16)
        pending[key]=params
    return pending

def campaign(manifest, output, run_limit=None, fail_fast=False, runner=None, version=None):
    if run_limit is not None and run_limit<1:
        raise ValueError("--run-limit must be at least one")
    jobs=plan(manifest)
    if runner is None:
        runner=importlib.import_module("wilson_study").run_study
    version=version or current_engine_version()
    path=Path(output); path.mkdir(parents=True,exist_ok=True)
    sql=sqlite3.connect(path/'jobs.sqlite3',timeout=20)
    sql.execute('PRAGMA journal_mode=WAL')
    sql.execute('CREATE TABLE IF NOT EXISTS attempts (id INTEGER PRIMARY KEY, job TEXT, engine TEXT, status TEXT, params TEXT, result TEXT, seconds REAL, created REAL)')
    sql.execute('CREATE INDEX IF NOT EXISTS attempt_lookup ON attempts (job,engine,status)')
    sql.commit()
    n_ok=n_fail=n_skip=n_run=0
    issues=[]
    try:
        for key,params in jobs.items():
            if sql.execute("SELECT 1 FROM attempts WHERE job=? AND engine=? AND status='ok' LIMIT 1",(key,version)).fetchone():
                n_skip+=1
                continue
            if run_limit is not None and n_run>=run_limit: continue
            n_run+=1
            now=time.monotonic()
            try:
                result=runner(**params)
                if not isinstance(result,dict):
                    raise TypeError("Wilson study must return a report object")
                report=read_portable_report(result)
                encoded=canonical(report)
                status='ok'; n_ok+=1
            except Exception as e:
                encoded=canonical({"kind":type(e).__name__,"error":str(e)})
                status='failed'; n_fail+=1
                issues.append({"job":key,"error":str(e)})
            with sql:
                sql.execute("INSERT INTO attempts (job,engine,status,params,result,seconds,created) VALUES (?,?,?,?,?,?,?)",
                            (key,version,status,canonical(params),encoded,time.monotonic()-now,time.time()))
            if status=='failed' and fail_fast: break
        # Atomic audit export: include failures instead of replacing them on retry.
        tmp=path/'attempts.jsonl.tmp'
        with tmp.open('w',encoding='utf-8') as f:
            for i,j,e,s,p,r,w,t in sql.execute("SELECT id,job,engine,status,params,result,seconds,created FROM attempts ORDER BY id"):
                f.write(canonical(dict(attempt=i,job=j,engine=e,status=s,params=json.loads(p),result=json.loads(r),seconds=w,created=t))+'\n')
        tmp.replace(path/'attempts.jsonl')
    finally:
        sql.close()
    return dict(method=METHOD,question=manifest.get('question'),planned=len(jobs),ok=n_ok,failed=n_fail,
                skipped=n_skip,not_run=len(jobs)-n_run-n_skip,issues=issues,
                verdict="numerical diagnostic only; no proof or disproof",ledger=str(path/'attempts.jsonl'))

def moment_bridge(c0,c2,c4,n):
    notes=[]
    if n<1 or not all(map(math.isfinite,(c0,c2,c4))) or c0<=0:
        return dict(status="ungraded",reason="need C0 > 0, finite inputs, and n >= 1")
    d=(c0-c2)/c0
    e=(c0-2*c2+c4)/c0
    if not 0<d<=1 or not d*d<=e<=d:
        return dict(status="ungraded",d=d,e=e,reason="moments outside exact positive-transfer conditions; no clipping")
    return dict(status="conditional algebra only",d=d,e=e,n=n,nd=n*d,kurtosis_ratio=e/(d*d),
                defect_lower_formula=n*d*d/(d+n*e),
                scope="Only a bound with exact inputs or separately certified error bars. Monte Carlo estimates are not certificates.")

def geometry(x,ell):
    if not ell>0 or not math.isfinite(ell):
        raise ValueError("ell must be finite and positive")
    display=[2/math.pi*math.atan(v/ell) for v in x]
    return dict(lattice_vertex=[str(v) for v in x],plot=display,
                shell=max(abs(v) for v in x).bit_length(),ell=ell,
                notes="Plot is floating point; integer coordinates are authoritative and the display wall has no dynamics.")

def main(argv=None):
    argparse_cli=argparse.ArgumentParser(prog="infinite-cube",description=__doc__)
    sub=argparse_cli.add_subparsers(dest='command',required=True)
    geom=sub.add_parser('geometry',help='map unchanged integer coordinates to the visual cube')
    geom.add_argument('x',type=int,nargs=3);geom.add_argument('--ell',type=float,default=1)
    br=sub.add_parser('bridge',help='inspect the two-moment defect formula without rounding hidden inputs')
    for key in ('c0','c2','c4'):
        br.add_argument('--'+key,type=float,required=True)
    br.add_argument('--n',type=int,required=True)
    ca=sub.add_parser('campaign',help='run/resume a Wilson study campaign')
    ca.add_argument('manifest',type=Path);ca.add_argument('--out',type=Path,required=True)
    ca.add_argument('--run-limit',type=int);ca.add_argument('--fail-fast',action='store_true')
    pl=sub.add_parser('plan',help='enumerate and deduplicate settings without running')
    pl.add_argument('manifest',type=Path)
    sp=sub.add_parser('spectrum',help='one-plaquette spectral control; see spectrum.py for advanced modes')
    sp.add_argument('--group',choices=['SU2','SU3'],default='SU2');sp.add_argument('--cut',type=int,default=5)
    sp.add_argument('--electric',type=float,default=1);sp.add_argument('--magnetic',type=float,default=2)
    ba=sub.add_parser('batch',help='generate many finite state and free-model controls')
    ba.add_argument('--out',default='results');ba.add_argument('--seed',type=int,default=47)
    ba.add_argument('--per-config',type=int,default=16)
    wi=sub.add_parser('wilson',help='one finite fixed-physical-time Wilson study')
    wi.add_argument('study_args',nargs=argparse.REMAINDER,help='pass Wilson arguments after --, or use wilson_study.py')
    sub.add_parser('collective-study',help='measure full Wilson square Gram matrices at spatial momenta')
    sub.add_parser('paired-future',help='certify paired-future variance from exact Gram enclosures')
    sub.add_parser('swap-overlap',help='compare exact swap acceptance before and after marginalization')
    sub.add_parser('block-screen',help='check finite-law block screening and variance factorization')
    sub.add_parser('vacuum-audit',help='check externally bounded periodic-to-vacuum errors')
    sub.add_parser('periodic-wrap',help='bound wraparound in a finite periodic correlation test')
    sub.add_parser('spectral-ledger',help='audit conditional spectral moment evidence and exact edge controls')
    sub.add_parser('physical-loop-study',help='audit matched physical loops on a series of finer grids')
    sub.add_parser('word-study',help='sample a full centered Gram matrix on a finite local-word family')
    sub.add_parser('gram-audit',help='audit a Gram inequality and look for hidden directions')
    sub.add_parser('rare-bridge',help='audit a rooted SU(2) exceptional-cluster bridge bound')
    sub.add_parser('pinned-bridge',help='test how temporal endpoint curvature persists in a nonlinear shear slab')
    sub.add_parser('isotropic-block-bound',help='check a weak-isotropic rough-block transfer estimate')
    sub.add_parser('random-lag-bound',help='audit the exact SU(2) anisotropic repeated-visit certificate')
    sub.add_parser('interface-variance',help='probe joint SU(2) window and block-update variances')
    sub.add_parser('interface-covariance',help='scan all periodic crossing-face Fourier modes')
    sub.add_parser('gaussian-observation',help='audit Gaussian path crossings under square reweighting')
    sub.add_parser('exceptional-energy',help='compare weighted event mass to conditional replica energy')
    sub.add_parser('layer-escape',help='test persistence across Wilson time layers')
    sub.add_parser('exterior-memory',help='measure Wilson slab exterior prediction')
    av=list(sys.argv[1:] if argv is None else argv)
    if av and av[0] == 'interface-variance':
        from interface_variance import cli
        return cli(av[1:])
    if av and av[0] in {'exterior-memory', 'periodic-wrap', 'wilson', 'gram-audit', 'isotropic-block-bound', 'random-lag-bound', 'vacuum-audit', 'layer-escape', 'swap-overlap', 'rare-bridge', 'block-screen', 'paired-future', 'pinned-bridge', 'interface-covariance', 'gaussian-observation', 'exceptional-energy', 'spectral-ledger', 'physical-loop-study', 'word-study', 'collective-study'}:
        engine={'wilson': 'wilson_study', 'word-study': 'word_study', 'gram-audit': 'gram_audit', 'rare-bridge': 'rare_bridge', 'pinned-bridge': 'pinned_bridge', 'random-lag-bound': 'random_lag_bound', 'isotropic-block-bound': 'isotropic_block_bound', 'physical-loop-study': 'physical_loop_study', 'spectral-ledger': 'spectral_ledger', 'collective-study': 'collective_study', 'vacuum-audit': 'vacuum_audit', 'swap-overlap': 'swap_overlap', 'block-screen': 'block_screen', 'paired-future': 'paired_future', 'periodic-wrap': 'periodic_wrap', 'interface-covariance': 'interface_covariance', 'gaussian-observation': 'gaussian_observation', 'exceptional-energy': 'exceptional_energy', 'layer-escape': 'layer_escape', 'exterior-memory': 'exterior_memory'}[av[0]]
        agent=importlib.import_module(engine)
        parser=argparse.ArgumentParser(prog=f'infinite-cube {av[0]}',description=agent.__doc__)
        agent.add_arguments(parser)
        args=parser.parse_args(av[2:] if av[1:2]==['--'] else av[1:])
        try:
            val=agent.run_from_args(args)
        except (ValueError,OSError) as exc:
            parser.error(str(exc))
        print(json.dumps(read_portable_report(val),indent=2,allow_nan=False))
        return 0
    a=argparse_cli.parse_args(av)
    if a.command=='geometry':val=geometry(a.x,a.ell)
    elif a.command=='bridge':val=moment_bridge(a.c0,a.c2,a.c4,a.n)
    elif a.command=='plan':
        j=plan(json.loads(a.manifest.read_text()))
        val=dict(planned=len(j),first_jobs=list(j.items())[:10],simulations_run=0)
    elif a.command=='campaign':val=campaign(json.loads(a.manifest.read_text()),a.out,a.run_limit,a.fail_fast)
    elif a.command=='spectrum':
        from spectrum import spectrum
        val=spectrum(a.group,a.cut,a.electric,a.magnetic)
    elif a.command=='batch':
        from spectrum import write_batches
        val=write_batches(a.out,a.seed,a.per_config)
    print(json.dumps(read_portable_report(val),indent=2,allow_nan=False))
    if a.command=='campaign' and val['failed']:return 1
    return 0

if __name__=='__main__':
    try: raise SystemExit(main())
    except (ValueError,TypeError,OSError) as e:
        sys.exit(f"infinite-cube: {e}")
