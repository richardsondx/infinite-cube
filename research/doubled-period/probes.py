"""50 sequential executed, scope-tagged Forge test cases.
Some are exact adversarial controls, not separate Wilson calculations.
The actual compact graph never changes physical size as the mesh refines here.
"""
from certifier import *
from math import asinh, exp, pi, sin, sqrt
import json
from pathlib import Path

out=Path("ledger.jsonl")
out.write_text("")
rows=[]
def add(leaf,scope,observation,next_action):
    row={"probe":len(rows)+1,"leaf":leaf,"scope":scope,"observation":observation,"next":next_action}
    rows.append(row)
    with out.open("a") as f: f.write(json.dumps(row)+"\n")
def p(s): return sum(x*x for x in s)/sum(s)**2
def check(label,scope,fn,next_action):
    assert fn()
    add(label,scope,"control passed",next_action)

s="exact spectral control"
r=F(1,2)
check("sharp rank-two purity threshold",s,lambda:p([1,r])==(1+r*r)/(1+r)**2,"try hidden degeneracy")
check("two vacua cannot pass",s,lambda:not verify_ratio(p([1,1]),F(99,100)),"try a hidden almost-vacuum")
check("a hidden near-unit state cannot pass",s,lambda:not verify_ratio(p([1,F(999,1000)]),F(9,10)),"try high multiplicity despite a gap")
check("many gapped modes can fail purity",s,lambda:p([1]+[F(1,10)]*100)<F(1,2),"test low-volume false negative")
check("gapped tensor product loses global purity",s,lambda:p([1,F(1,2)])**2<F(1,2),"keep criterion at fixed volume")
check("bounded trace does not imply low spectrum",s,lambda:p([1,F(99,100)])<F(51,100),"audit period matching")
base={"action_hash":"control","mesh":"a","box":"R","group":"SU2","physical_sector":"all invariant","normalization":"same","steps":2,"lo":F(1),"hi":F(1)}
b=dict(base,steps=4)
for field,replacement in [("steps",5),("box","wrong"),("mesh","wrong"),("group","wrong"),("physical_sector","neutral only"),("normalization","wrong"),("action_hash","wrong")]:
    try: matched_intervals(base,dict(b,**{field:replacement}))
    except ValueError: add("reject mismatch: "+field,"exact provenance control","rejected","test next mismatch or correct packet")
    else: raise AssertionError(field)
check("common exponential normalization cancels",s,lambda:purity(F(3),F(3),F(9),F(9))==1,"test uncertainty handling")
check("interval ratio uses opposing endpoints",s,lambda:purity(F(2),F(5,2),F(4),F(41,10))==F(16,25),"test midpoint bridge")
check("bridge Hellinger budget is an exact gate",s,lambda:verify_ratio(bridge_lower(F(1,25)),F(1,2)),"test bridge false negative")
check("loose bridge budget fails closed",s,lambda:not verify_ratio(bridge_lower(F(3,10)),F(9,10)),"use actual compact patch")
check("signed interpolation preserves certified margin",s,lambda:verify_ratio(interpolation(F(9,10),[(F(0),F(1),F(-1,20),F(1,20))]),F(1,2)),"attack sign/error optimism")
check("interpolation cannot hide adverse drift",s,lambda:not verify_ratio(interpolation(F(9,10),[(F(0),F(1),F(-1,2),F(1,2))]),F(1,2)),"release actual shared link")

scope="actual SU(2) Wilson; two released squares; fixed graph; rational certificate"
# First compare anchor and improved vacuum trial; then sequentially bisect the
# boundary of the method. Bisection finds a pass/fail bracket, not a theorem
# of monotonicity and not the physical point of gap closure.
for beta in [F(1),F(2),F(21,10)]:
    for trial in [False,True]:
        x=theta_bound(beta,beta,cut=5,trial=trial)
        assert x["ratio_upper"] is not None
        add("shared-link vacuum trial and normalized electric comparison",scope,
            {"beta":str(beta),"improved":trial,"r_hi":float(x["ratio_upper"]),"p_lo":float(x["p_lower"])},
            "use larger coupling or improved vacuum trial")
lo,hi=F(21,10),F(23,10)
x=theta_bound(hi,hi,cut=5)
assert x["ratio_upper"] is None
add("test end of coupling bracket",scope,{"beta":str(hi),"which":"certificate fails"},"bisect method boundary")
for _ in range(9):
    g=(lo+hi)/2
    x=theta_bound(g,g,cut=5)
    ok=x["ratio_upper"] is not None
    add("isotropic comparison threshold bisection",scope,{"beta":str(g),"certifies":ok,"r_hi":float(x["ratio_upper"]) if ok else None},
        "bisect remaining bracket; this measures the method's reach, not the physical gap")
    if ok: lo=g
    else: hi=g

# Before trying to carry this to refinement, test the matched doubled-period
# metric at five increased step counts, selected from the preceding result.
for beta,steps in [(F(1),1),(F(2),1),(F(2),4),(F(2),8),(F(2),12)]:
    x=theta_bound(beta,beta,cut=8,steps=steps)
    q=x["p_lower"]
    add("actual doubled-period purity enclosure",scope,{"beta":str(beta),"steps":steps,"p_lo":float(q),"strictly_above_half":q>F(1,2),"certifies_r_below_half":verify_ratio(q,F(1,2))},
        "use larger lag if certificate fails; otherwise examine fixed physical refinement")

# Exactly soluble oscillator purity controls at increasing fixed physical size.
# Product weights commute; the scalar subset gives a rigorous analytic upper
# for full trace purity (proof in README); numeric displays only.
for R,t in [(1,1),(2,1),(4,1),(8,1),(16,1),(16,8)]:
    upper=1.
    modes=0
    for i in range(1,3):
        for j in range(1,3):
            if i==j==2: continue
            a=exp(-2*pi*sqrt(i*i+j*j)*t/R)
            upper *= (1-a)
            modes+=1
    add("independent soft scalar oscillator control","Gaussian ordered-limit reference; not a tuned Wilson inequality",
        {"side":R,"time":t,"soft_modes":modes,"upper_numeric":upper},"look for nonlinear estimate, not a closer Gaussian surrogate")
for shift in (F(1,10),F(-1,10),F(0)):
    # Three signed derivative cases on exactly solvable commuting systems.
    # Z_n = 1 + r^n; d log P/d log r = -2r(1-r)/[(1+r²)(1+r)] at n=1.
    deriv=F(-2)*r*(1-r)*shift/((1+r*r)*(1+r))
    assert (deriv==0 if shift==0 else deriv*shift<0)
    add("seam interpolation sign control",s,{"log_r_derivative":str(shift),"log_p_derivative":str(deriv)},
        "require sign control from actual Wilson bridge; positivity alone gives no sign")
check("adding states need not decrease purity; use the vacuum-weight bound instead",s,
      lambda:p([1,F(99,100)]+[F(1,100)]*1000)>p([1]+[F(1,100)]*1000),
      "certify the tuned Wilson bridge overlap or a signed matching derivative throughout refinement")
assert len(rows)==50,len(rows)
print(json.dumps({"probes":len(rows),"actual_compact_Wilson":sum(i["scope"]==scope for i in rows),"comparison_bracket":[float(lo),float(hi)]},indent=2))
