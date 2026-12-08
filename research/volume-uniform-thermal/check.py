"""Exact arithmetic margins and interval checks; not a Wilson simulation."""
from fractions import Fraction as F
import json

def check():
    z=F(2,5)**8
    epsilon_bound=(1+z)/(1-z)**3-1
    assert epsilon_bound<F(1,256)
    J=128
    kappa=F(1,2**20)
    endpoint_per_b=F(8,J)+F(2,255)+32*kappa*J
    spatial_per_b=384*kappa*J
    unweighted=2*endpoint_per_b+spatial_per_b
    assert unweighted<F(1,4) and 2*unweighted<F(1,2)
    assert 8*kappa*J<F(1,2) and 16*kappa<F(1,2)
    # A ring pinned at 0 is entered as 1,..,M-1. No accepted block wraps.
    checked=0
    for n in (1,2,5,12):
        b=J*n
        assert F(1,258)*F(b+1,n)<=F(1,2)
        for M in (2*b+3,3*b+1,4*b+7):
            for t in range(M):
                # Allowed starts 1 <= i <= M-b.
                covers=max(0,min(M-b,t)-max(1,t-b+1)+1)
                lo=int(1<=t+1<=M-b)
                hi=int(1<=t-b<=M-b)
                assert lo+hi<=2 and covers<=b
                if min(t,M-t)>=b:
                    assert covers==b
                checked+=1
    return {"bare_bridge_sup_deviation_upper":float(epsilon_bound),
            "unweighted_influence_per_block_exact":str(unweighted),
            "weighted_influence_per_block_upper":float(2*unweighted),
            "uniform_decay_rate_per_time":"1/258","spatial_interaction_per_physical_time":"1/1048576",
            "checked_ring_site_counts":checked,
            "claim_scope":"fixed spatial mesh and small anisotropic interacting SU(2), not Clay"}
if __name__=='__main__':
    print(json.dumps(check(),indent=2))
