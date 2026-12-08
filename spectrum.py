#!/usr/bin/env python3
"""Finite one-plaquette Hamiltonian calibrator and infinite free-grid controls."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

GROUPS = {'SU2': {'dimension': 3, 'rank': 1, 'center': 'Z/2', 'N': 2},
          'SU3': {'dimension': 8, 'rank': 2, 'center': 'Z/3', 'N': 3}}

def reps(group, cut):
    if group == 'SU2':
        return [(n,) for n in range(cut + 1)]
    return [(p, d-p) for d in range(cut + 1) for p in range(d + 1)]

def casimir(group, label):
    if group == 'SU2':
        n, = label
        return n*(n+2)/4
    p,q=label
    return (p*p+q*q+p*q+3*p+3*q)/3

def fundamental(group, label):
    if group == 'SU2':
        n, = label
        return [(j,) for j in [n-1,n+1] if j>=0]
    p,q=label
    return [x for x in [(p+1,q), (p-1,q+1), (p,q-1)] if min(x)>=0]

def model(group, cut, electric, magnetic):
    if cut<1 or electric<=0 or magnetic<0:
        raise ValueError('Require cut >= 1, electric > 0, and magnetic >= 0.')
    rr = reps(group,cut)
    idx = {r: i for i,r in enumerate(rr)}
    f = np.zeros((len(rr),len(rr)))
    for i,r in enumerate(rr):
        for s in fundamental(group,r):
            if s in idx:
                f[idx[s],i] += 1
    e = np.array([4*electric*casimir(group,r) for r in rr])
    b = magnetic*(np.eye(len(rr))-(f+f.T)/(2*GROUPS[group]['N']))
    return rr,np.diag(e)+b,e,b

def next_floor(group,cut,electric):
    rr = reps(group,cut+1)
    return min(4*electric*casimir(group,r) for r in rr if sum(r)==cut+1)

def spectrum(group,cut,electric,magnetic):
    rr,H,_,_=model(group,cut,electric,magnetic)
    upper=eigh(H,subset_by_index=[0,1],eigvals_only=True)
    c=next_floor(group,cut,electric)
    # This is an analytic enclosure formula, evaluated in floating point.
    # B joins only the outer retained shell to the first omitted shell.
    larger,HH,_,_=model(group,cut+1,electric,magnetic)
    B=HH[len(rr):,:len(rr)]
    eta=float(np.linalg.norm(B,2)**2)
    lower=[max(0,float(e-eta/(c-e))) if c>e else 0. for e in upper]
    return {"ground": [lower[0],float(upper[0])], "excited": [lower[1],float(upper[1])],
            "gap": [max(0, lower[1]-float(upper[0])),float(upper[1])-lower[0]],
            "retained":len(rr),"omitted_electric_floor":c,"coupling_norm_sq":eta,
            "status":"analytic enclosure formula, float evaluation; isolated plaquette only"}

def cube(x,ell=1):
    return 2/np.pi*np.arctan(np.asarray(x,dtype=float)/ell)

def packet_energy(side,mass,a=1):
    # Product of Dirichlet sine windows, extended by zero to Z^3.
    # Returns sqrt(<f, (m^2 - Delta_a) f>); variational upper bound for <f,Hf>.
    return float(np.sqrt(mass*mass+12/a**2*np.sin(np.pi/(2*(side+1)))**2))

def write_batches(directory,seed,per_config=16):
    if not 1<=per_config<=256:
        raise ValueError("per_config must be between 1 and 256")
    d=Path(directory);d.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(seed)
    def write(name,data):
        with (d/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    windows=[]
    for mass,side in product((0,.25,1),(4,8,16,32,64,128,256,512,1024)):
        for center in ((0,0,0),(side,0,0),(side,side,0),(side,side,side)):
            windows.append(dict(mass=mass,support_side=side,center=str(center),display=str(cube(center).tolist()),
                                rms_quantum_energy=packet_energy(side,mass),infinite_grid_exact_gap=mass))
    write('infinite_grid_controls.csv',windows)
    rows=[]; summary=[]
    for group,cut,el,mag in product(GROUPS,(2,3,4,5),(.25,.5,1.,2.),(0.,.5,2.,8.)):
        rr,H,e,b=model(group,cut,el,mag)
        vals,V=eigh(H,subset_by_index=[0,1])
        enc=spectrum(group,cut,el,mag)
        i=len(summary)
        summary.append(dict(config=i,group=group,cut=cut,electric=el,magnetic=mag,**enc))
        strategies=('dense','near_ground','high_irrep','outer_shell')
        for j in range(per_config):
            method=strategies[j%4]
            v=rng.normal(size=len(rr))+1j*rng.normal(size=len(rr))
            if method=='near_ground':
                v=V[:,0]+.035*v
            elif method=='outer_shell':
                v *= np.array([sum(r)==cut for r in rr])
            elif method=='high_irrep':
                v *= (np.arange(len(rr))+1)**2
            # Measure in the finite Ritz-vacuum complement; not exact continuum centering.
            v-=V[:,0]*np.vdot(V[:,0],v)
            v/=np.linalg.norm(v)
            E=float(np.dot(e,np.abs(v)**2))
            B=float(np.vdot(v,b@v).real)
            rows.append(dict(config=i,group=group,cut=cut,electric=el,magnetic=mag,trial=j,
                             strategy=method,state=[(float(z.real),float(z.imag)) for z in v],
                             electric_energy=E,magnetic_energy=B,total_energy=E+B,
                             energy_above_ritz_ground=E+B-vals[0],ritz_gap=vals[1]-vals[0],
                             scope='finite Ritz-space trial state only'))
    write('gauge_states.csv',rows)
    (d/'plaquette_spectra.json').write_text(json.dumps(summary,indent=2)+'\n')
    return {'seed':seed,'gauge_states':len(rows),'plaquette_configs':len(summary),'infinite_grid_controls':len(windows),
            'positive_plaquette_gap_lower_endpoints':sum(x['gap'][0]>0 for x in summary)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    sp=s.add_parser('plaquette');sp.add_argument('--group',choices=GROUPS,default='SU2')
    sp.add_argument('--cut',type=int,default=5)
    sp.add_argument('--electric',type=float,default=1)
    sp.add_argument('--magnetic',type=float,default=2)
    bt=s.add_parser('batch');bt.add_argument('--out',default='results');bt.add_argument('--seed',type=int,default=47);bt.add_argument('--per-config',type=int,default=16)
    s.add_parser('groups')
    a=p.parse_args()
    output=GROUPS if a.mode=='groups' else (write_batches(a.out,a.seed,a.per_config) if a.mode=='batch'
             else spectrum(a.group,a.cut,a.electric,a.magnetic))
    print(json.dumps(output,indent=2))
if __name__=='__main__':
    main()
