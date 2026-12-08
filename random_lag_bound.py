"""Exact arithmetic for the anisotropic Wilson random-lag persistence benchmark."""
from fractions import Fraction as F
import argparse,json

def volume_envelope(size):
    if not isinstance(size,int) or not 1<=size<=10_000:
        raise ValueError('support-links must be an integer in [1,10000]')
    q=F(4,5);d=1-q
    s0=1/d;s1=q/d**2;s2=q*(1+q)/d**3;s3=q*(1+4*q+q*q)/d**4
    return 3*size*(8*s3+36*s2+54*s1+27*s0)

def certificate(support_links=4,keep=None):
    A=volume_envelope(support_links)
    # Decay is bounded above by (258/259)^J. Find the least acceptable J>=128.
    r=F(258,259)
    passes=lambda j: 514*A*r**j <= F(1,8)
    if keep is None:
        lo,hi=127,256
        while not passes(hi):hi*=2
        while hi-lo>1:
            j=(lo+hi)//2
            if passes(j):hi=j
            else:lo=j
        keep=hi
    if not isinstance(keep,int) or not 128<=keep<=20000:
        raise ValueError('waiting-time must be an integer in [128,20000]')
    if not passes(keep):raise ValueError('waiting-time is too short for the certified tail')
    influence=F(5,2)*F(6377,32640)
    assert influence<F(1,2)
    pi_bound=F(1,2)*F(257,255)**2*F(8192,8191)
    assert pi_bound<F(33,64)
    result={
        "scope":"finite-volume SU(2) stationary anisotropic transfer, uniform in spatial box and temporal mesh; fixed spatial spacing",
        "event":"negative normalized trace of one specified spatial plaquette",
        "couplings":"beta_temporal=N and 0<beta_spatial*N<=1/1048576",
        "support_links_for_mixing_prefactor":support_links,
        "spatial_weight_sum_upper":str(A),
        "weighted_influence_per_block_upper":str(influence),
        "physical_observation_window":[keep,keep+1],
        "lag_sampling":"uniformly choose one of the N lattice steps from J*N through J*N+N-1, independently each observation",
        "mixing_error_upper_display":float(514*A*r**keep),
        "stationary_probability_upper_exact":str(pi_bound),
        "visit_upper_exact":"41/64","m_visit_upper":"(41/64)^m",
        "limitations":"Analytic arithmetic check only. No isotropic or spatial continuum claim, no certified sample variance."
    }
    return result

def add_arguments(p):
    p.add_argument('--support-links',type=int,default=4)
    p.add_argument('--waiting-time',type=int,default=None)
def run_from_args(a):return certificate(a.support_links,a.waiting_time)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);add_arguments(p)
    print(json.dumps(run_from_args(p.parse_args()),indent=2))
