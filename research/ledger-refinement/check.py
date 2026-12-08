"""Exact arithmetic controls for a phase-safe ledger and refinement comparison."""
from __future__ import annotations
import json
from fractions import Fraction as F
from math import log
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from spectral_ledger import bessel_interval


def phase_transfer():
    # Mixture of two phases with means +/-3, and a normalized physical
    # excitation with transfer eigenvalue 1/2 or 1/4 respectively.
    def c(k):
        return 9+(F(1,2)**k+F(1,4)**k)/2
    def m(k):
        return c(k)-2*c(k+1)+c(k+2)
    def row(k):
        return F(1,8)*F(1,2)**k+F(9,32)*F(1,4)**k
    assert [m(k) for k in range(24)]==[row(k) for k in range(24)]
    z=F(3,2)
    bound=F(1,8)/(1-z/2)+F(9,32)/(1-z/4)
    assert bound==F(19,20)
    assert sum(m(k)*z**k for k in range(64))<bound
    return {"unfiltered_late_time_limit":"9","filtered_m0":str(m(0)),
            "filtered_generating_value_at_3/2":str(bound),"physical_transfer_edge":"1/2"}


def refinement(epsilon,eta,delta):
    # If coarse compression retains (1-eps)*D_c, omitted block >= 2δ I,
    # and B C^{-1} B* <= eta A, square completion verifies this much loss.
    if not 0<delta<=1 or not 0<=epsilon<1 or not 0<=eta<F(1,2):
        raise ValueError("invalid defect or loss bounds")
    return (1-epsilon)*(1-2*eta)*delta


def controls():
    # Good comparison: A=0.45, C=0.75, B=0.1; exact eta=B²/(AC).
    delta=F(1,3); a=F(9,20); c=F(3,4); b=F(1,10)
    ep=F(1,8); eta=b*b/(a*c)
    out=refinement(ep,eta,delta)
    assert a>=(1-ep)*delta and c>=2*delta
    assert min(a-out,c-out)>0 and (a-out)*(c-out)>b*b
    # Equal diagonal defects can hide an almost-null mixed vector.
    x=F(1,1000); a=c=F(1,2); b=a-x
    assert a-abs(b)==x and a+abs(b)<1
    # Per-step loss -> 0 is insufficient when the losses are not summable.
    product=F(1)
    for j in range(1,65):
        product*=F(j,j+1)
    assert product==F(1,65)
    # Summable known budgets leave a positive common anchor.
    # epsilon_j=1/2^(j+4), eta_j=1/2^(j+5), j>=0; sum(epsilon+2eta)=1/4.
    product=F(1)
    for j in range(64):
        product*=refinement(F(1,2**(j+4)),F(1,2**(j+5)),F(1))
    assert product>F(3,4)
    return {"conditional_one_step_floor":str(out),"mixing_counterexample_defect":"1/1000",
            "nonsummable_factor_depth_64":"1/65","summable_factor_floor":"3/4"}


def zero_spatial_wilson():
    # Fix transfer of each fixed-physical 4*2^j-link square at 1/2.
    # For each mesh this is achievable by adjusting the temporal convolution
    # coefficient in (0,1). This is not the weak-isotropic coupling trajectory.
    rows=[]
    for j in range(7):
        p=4*2**j
        physical_energy_fine_plaquette=log(2)*4/p  # tau=1
        rows.append({"dyadic_step":j,"fixed_square_perimeter_links":p,
                     "fixed_square_transfer":"1/2",
                     "one_fine_plaquette_energy_in_log2_units":str(F(4,p)),
                     "one_fine_plaquette_energy":physical_energy_fine_plaquette})
    assert rows[-1]["one_fine_plaquette_energy_in_log2_units"]=="1/64"
    return rows


def characters():
    # b=b_t=2, beta_t=4. Enclose the first three nontrivial irreps.
    normlo,normhi=bessel_interval(1,F(4),24)
    rows=[]
    for n,expected in ((2,F(1875,10000)),(3,F(1367,100000)),(4,F(4434,10000000))):
        lo,hi=bessel_interval(n,F(4),24)
        a,b=(lo/normhi)**4,(hi/normlo)**4
        assert expected < a <= b < expected+F(1,10000)
        rows.append({"irrep_dimension":n,"blocked_multiplier_display":float((a+b)/2)})
    return rows


if __name__=="__main__":
    print(json.dumps({"phase_mixture":phase_transfer(),"refinement":controls(),
                      "zero_spatial_wilson":zero_spatial_wilson(),"blocked_character_controls":characters()},indent=2))
