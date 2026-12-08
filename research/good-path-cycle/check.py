"""12 exact probes of what a good-path Wilson Gram audit can certify.

These are algebraic controls, not Wilson samples or a continuum construction.
"""
from fractions import Fraction as F
import json

def diag(*d):
    return [[F(x if i == j else 0) for j in range(len(d))] for i,x in enumerate(d)]
def sub(x,y):
    return [[a-b for a,b in zip(r,s)] for r,s in zip(x,y)]
def mul(x,y):
    return [[sum(a*b for a,b in zip(r,s)) for s in zip(*y)] for r in x]
def trace(x):
    return sum(r[i] for i,r in enumerate(x))
def psd(a):
    a=[[F(x) for x in r] for r in a]
    while a:
        p=a[0][0]
        if p < 0 or (not p and any(a[0][1:])):
            return False
        a=[[a[i][j]-(a[i][0]*a[0][j]/p if p else 0)
            for j in range(1,len(a))] for i in range(1,len(a))]
    return True

def run():
    report=[]
    def record(name, result, next_test, condition):
        if not condition:
            raise AssertionError(name)
        report.append({"cycle":len(report)+1,"test":name,"observed":result,"next":next_test})
    # 1. K_B <= p T entrywise, not in matrix order.
    t=[[F(1,2)]*2 for _ in range(2)]
    b=diag(F(1,4),F(1,4))
    record("Kernel dominance is not Loewner dominance","p=1/2; pT-K_B has eigenvalue -1/4",
           "Keep the vacuum projection of the unrestricted kernel, not that of the good kernel.",
           all(v>=0 for row in sub([[F(1,4)]*2 for _ in range(2)],b) for v in row)
           and not psd(sub([[F(1,4)]*2 for _ in range(2)],b)))
    # 2. The good kernel need not preserve the vacuum or the excited space.
    g=sub(t,[[F(1,4),0],[0,0]])
    record("Good kernel changes the vacuum","K_G 1=(3/4,1)",
           "Measure the fixed projected quadratic form; do not fit the new Perron state.",
           mul(g,[[1],[1]])==[[F(3,4)],[1]])
    # 3. Diagonals are not the full test.
    a=[[F(1,2),-F(1,4)],[-F(1,4),F(1,2)]]
    q=F(3,5)
    record("Diagonal fits miss a slow combination","Each diagonal ratio 1/2; difference direction 3/4",
           "Measure mixed Gram entries on each span.",a[0][0]<q and psd(a) and not psd(sub(diag(q,q),a)))
    # 4. Even exact all-lag moments of the span miss an orthogonal mode.
    q=F(3,4)
    fast,hidden=diag(F(1,2),F(1,8)),diag(F(1,2),F(99,100))
    record("Fixed-span all-lag data cannot see a dark state","Exactly the same visible moments 2^-j; opposite answer at q=3/4",
           "First diagnose modes that are coupled to the span; then close the uncoupled tail separately.",
           all(fast[0][0]**j==hidden[0][0]**j for j in range(33))
           and psd(sub(diag(q,q),fast)) and not psd(sub(diag(q,q),hidden)))
    # 5. Doubled lag recovers the exact squared cross-block.
    h=[[F(3,5),F(1,10)],[F(1,10),F(1,5)]]
    h2=mul(h,h); cross=h2[0][0]-h[0][0]**2
    record("Doubled lag prices coupling to omitted states","P H^2 P-(PHP)^2=1/100",
           "Test whether this residual alone detects a dark state.",psd(h) and cross==F(1,100))
    # 6. Residual alone can be precisely zero with a dark state.
    residual=mul(hidden,hidden)[0][0]-hidden[0][0]**2
    record("Zero doubled-lag residual does not close the tail","Orthogonal slow state leaves the cross-block residual exactly zero",
           "Use an independently justified upper bound on the omitted block.",residual==0 and not psd(sub(diag(q,q),hidden)))
    # 7. Square trace yields a rigorous (possibly loose) uniform tail reserve.
    tail2=trace(h2)-h[0][0]**2-2*cross
    record("Full squared trace accounts for the omitted block","tr(D^2)=1/25",
           "Use the reserve in a Schur test, not as an estimate of the candidate direction.",tail2==F(1,25))
    # 8. Schur gate beats the coarser sum of compression bounds.
    q,r=F(7,10),F(1,5)
    upper=h[0][0]+cross/(q-r)
    record("Schur test can beat adding two norms","31/50 <= 7/10; the looser sum is 4/5",
           "Stress the full trace bound against growing multiplicity.",upper==F(31,50) and upper<=q<h[0][0]+r and psd(sub(diag(q,q),h)))
    # 9. Multiplicity destroys a trace bound even without any slow eigenvalue.
    d=diag(*([F(1,8)]*100))
    record("Global trace can deteriorate while the true gap stays fixed","100 equal tail modes: squared trace 25/16, norm 1/8",
           "See if a local trace can replace the global one without a tail estimate.",
           trace(mul(d,d))==F(25,16) and psd(sub(diag(*([F(1,8)]*100)),d)))
    # 10. Local traces likewise miss omitted modes without a coverage identity.
    record("Restricted trace cannot replace the full trace","Visible square trace 1/4 in both examples",
           "Use finite-span proofs only over a justified, dense, matched continuum family.",mul(fast,fast)[0][0]==mul(hidden,hidden)[0][0]
           and trace(mul(fast,fast))!=trace(mul(hidden,hidden)))
    # 11. Absolute error must be compared with the margin, not a point estimate.
    q=F(3,4); g0=F(1,100); gt=F(3,500)
    e0,et=F(1,1000),F(1,500)
    record("Noisy Gram estimates must pay an absolute error reserve","Point margin 3/2000 < reserve 11/4000",
           "Only transfer independently bounded, well-conditioned spans and keep the order of limits.",
           0<q*g0-gt<q*e0+et and q*(g0-e0)-(gt+et)<0)
    # 12. Sharp cutoff at regulators need not be necessary for a limit.
    # The last coordinate e_N drifts to infinity in the nested core.
    for N in range(2,17):
        aN=diag(*([F(1,2)]*(N-1)+[F(N-1,N)]))
        assert all(aN[i][i]==F(1,2) for i in range(N-1))
    record("Follow fixed physical tests rather than a regulator-wide maximum","Moving mode ratio (N-1)/N tends to 1; every fixed core sees 1/2",
           "Next Wilson test: fixed coarse loop spans; certify a common continuum contraction and separately prove state matching/density.",
           N==16 and aN[-1][-1]==F(15,16))
    return report

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
