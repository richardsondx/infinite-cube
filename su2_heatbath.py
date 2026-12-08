"""Exact-in-law SU(2) local Gibbs updates for Wilson plaquette couplings."""
from __future__ import annotations
import numpy as np
from wilson4d import Wilson4D, dagger


def quaternion(rng,tilt):
    """Sample (t,x,y,z) on S³ with density proportional to exp(tilt*t)."""
    tilt=np.asarray(tilt,dtype=float)
    if tilt.ndim!=1 or not np.all(np.isfinite(tilt)) or np.any(tilt<0):
        raise ValueError("tilts must be finite and nonnegative")
    result=np.zeros((len(tilt),4))
    # Haar rejection at small tilt, avoiding division by zero.
    pending=np.flatnonzero(tilt<1)
    while len(pending):
        v=rng.normal(size=(len(pending),4))
        v/=np.linalg.norm(v,axis=1)[:,None]
        ok=rng.random(len(pending))<=np.exp(tilt[pending]*(v[:,0]-1))
        result[pending[ok]]=v[ok]
        pending=pending[~ok]
    # For tilt κ, y=κ(1-t) has gamma(3/2,1) density multiplied by
    # sqrt(1-y/(2κ)) on [0,2κ]. Direction of transverse part is uniform.
    pending=np.flatnonzero(tilt>=1)
    while len(pending):
        delta=rng.gamma(1.5,1,len(pending))/tilt[pending]
        ok=rng.random(len(pending))<=np.sqrt(np.clip(1-delta/2,0,1))
        t=1-delta[ok]
        xyz=rng.normal(size=(len(t),3))
        xyz/=np.linalg.norm(xyz,axis=1)[:,None]
        xyz*=np.sqrt(np.maximum(0,1-t**2))[:,None]
        result[pending[ok]]=np.column_stack((t,xyz))
        pending=pending[~ok]
    return result


def su2(q):
    t,x,y,z=q.T
    a=np.empty((len(q),2,2),complex)
    a[:,0,0]=t+1j*z;a[:,1,1]=t-1j*z
    a[:,0,1]=y+1j*x;a[:,1,0]=-y+1j*x
    return a


class SU2Heatbath(Wilson4D):
    """The same finite periodic Wilson target, using a different update kernel."""
    def __post_init__(self):
        super().__post_init__()
        if self.n!=2:
            raise ValueError("heat bath here is SU(2) only")

    def sweep(self):
        for mu in range(4):
            field=self.links[...,mu,:,:]
            for mask in self._parities:
                stap=self.staple(mu,weighted=True)[mask]
                tilt=np.sqrt(np.sum(np.abs(stap)**2,axis=(1,2))/2)
                normalized=np.broadcast_to(np.eye(2,dtype=complex),stap.shape).copy()
                np.divide(stap,tilt[:,None,None],out=normalized,where=tilt[:,None,None]>0)
                field[mask]=su2(quaternion(self.rng,tilt)) @ dagger(normalized)
        return 1.
