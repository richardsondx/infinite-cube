"""Exact positive and negative calibration of the ledger's logical gates."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from spectral_ledger import finite_twins,grade_moments


def run():
    # Exact gapped control; every partial positive series is bounded by direct sum.
    z=F(3,2)
    atoms=[(F(1,2),F(1,2)),(F(1,4),F(1,2))]
    bound=sum(w*(1-lam)**2/(1-z*lam) for lam,w in atoms)
    f=lambda n:sum(z**k*w*(1-lam)**2*lam**k for k in range(n+1) for lam,w in atoms)
    assert bound==F(19,20)
    assert all(f(n)<bound for n in (0,4,16,64))
    # Vacuum plus countably many diagonal states with lambda_n=1−2^(-n).
    # For q_n=1−2^(-n), the next state witnesses support (strictly) above q_n.
    rows=[]
    for n in (2,4,8,16,32):
        q=1-F(1,2**n);lam=1-F(1,2**(n+1))
        m0=(1-lam)**2
        data={"kind":"externally-bounded-filtered-moments","basis_description":"known exact diagonal model",
              "intervals":[[m0,m0],[lam*m0,lam*m0]]}
        w=grade_moments(data,q)
        assert w["support_above_q_if_input_valid"] and not w["can_certify_gap_from_finite_moments"]
        rows.append({"q":str(q),"lambda":str(lam),"margin":w["witnesses"][0]["signed_lower_bound"]})
    # Purely periodic thermal trace may read near 1 even though the selected
    # vacuum sees transfer eigenvalue 1/2. Both finite kernels are exact.
    lams=(F(1),F(1,2),F(99,200))
    action={(0,1):F(1,128),(1,0):F(1,128),(1,2):F(1),(2,1):F(1)}
    def trace_corr(N,k):
        return sum(lams[i]**(N-k)*lams[j]**k*x*x for (i,j),x in action.items())
    short=trace_corr(8,1)/trace_corr(8,0)
    long=trace_corr(64,1)/trace_corr(64,0)
    assert short>F(9,10) and abs(long-F(1,2))<F(1,10**9)
    twins=finite_twins(12)
    assert twins["gapped_radius"]=="2" and twins["gapless_radius"]=="1"
    return {"gapped_control_all_depth_bound":str(bound),"gapped_edge":"1/2",
            "gapless_control_witnesses":rows,"finite_twins_match":twins["matched_moments_inclusive"],
            "thermal_control":{"selected_vacuum_ratio":"1/2","finite_period_8_ratio":float(short),
                               "finite_period_64_ratio":float(long)},
            "scope":"exact calibration models; not sampled Wilson evidence"}

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
