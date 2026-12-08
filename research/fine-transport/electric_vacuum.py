"""Exact all-spin purity and covariance on the soluble SU(2) Wilson square."""
from fractions import Fraction as F
import json
from math import floor,ceil
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from spectral_ledger import bessel_interval
from vacuum_audit import grading


def control(beta=F(4),period=8,lag=1,cut=8):
    if not (period>lag>=1 and cut>=2 and 0<beta<2*(cut+1)):
        raise ValueError("tail ratio must be < 1 and lag shorter than period")
    I1=bessel_interval(1,beta,32)
    lam=[(F(1),F(1))]
    for n in range(2,cut+2):
        lo,hi=bessel_interval(n,beta,32)
        lam.append(((lo/I1[1])**4,(hi/I1[0])**4))
    # Beyond n=cut the bessel-series termwise adjacent ratio is bounded
    # by beta/(2(n+1)). The trace tail starts at n=cut+1, whose interval is known.
    def tail(m):
        r=(beta/(2*(cut+1)))**(4*m)
        return lam[cut][1]**m/(1-r)
    def z(m):
        return (sum(x[0]**m for x in lam[:cut]),
                sum(x[1]**m for x in lam[:cut])+tail(m))
    def purity(m):
        return z(2*m)[0]/z(m)[1]**2
    def cov(j):
        totals=[]
        for i in (0,1):
            val=sum(lam[n][i]**(period-j)*lam[n+1][i]**j
                   +lam[n+1][i]**(period-j)*lam[n][i]**j for n in range(cut))/4
            totals.append(val)
        totals[1]+=tail(period)/2
        return [totals[0]/z(period)[1],totals[1]/z(period)[0]]
    grid=10**14
    down=lambda x:F(floor(x*grid),grid)
    up=lambda x:F(ceil(x*grid),grid)
    closed=lambda bounds:[down(bounds[0]),up(bounds[1])]
    result=grading({"kind":"externally-enclosed-periodic-wilson",
      "description":"zero-spatial-coupling SU2 square fundamental normalized trace", "period_steps":period,
      "lag_steps":lag,"purity_lower_period":down(purity(period)),"purity_lower_arc":down(purity(period-lag)),
      "probe_sup_upper":1,"q":"1/4","periodic_reference":closed(cov(0)),"periodic_lagged":closed(cov(lag))})
    assert result["if_all_input_bounds_valid"]=="positive frozen-direction contrast"
    # Vacuum C0=1/4 and C1=lambda_2/4 on the first excitation.
    vac=(F(1,16)-lam[1][1]/4,F(1,16)-lam[1][0]/4)
    lo,hi=map(F,result["signed_vacuum_contrast_interval"])
    assert lo < vac[0] <= vac[1] < hi
    return {"beta_temporal":str(beta),"temporal_period_lattice_steps":period,"lag_lattice_steps":lag,
            "explicit_spins_retained":cut,"infinite_spin_tail_included":True,
            "periodic_reference_display":list(map(float,cov(0))),"periodic_lagged_display":list(map(float,cov(lag))),
            "rigorous_purity_lower_full_display":float(purity(period)),
            "rigorous_purity_lower_arc_display":float(purity(period-lag)),
            "vacuum_contrast_interval_display":[float(lo),float(hi)],
            "analytic_vacuum_contrast_display":list(map(float,vac)),
            "verdict":result["if_all_input_bounds_valid"],
            "scope":"single isolated SU2 Wilson square at beta_spatial=0; no claim about full isotropic theory"}

if __name__=="__main__":
    print(json.dumps(control(),indent=2))
