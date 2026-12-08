from fractions import Fraction as Q


def check(pairs, n):
    d = sum(w*s for w, s in pairs)
    e = sum(w*s*s for w, s in pairs)
    expected = sum(w*(1-(1-s)**n) for w,s in pairs)
    assert expected >= n*d*d/(d+n*e)
    return d, e, expected


grids=0
for k in range(1, 9):
    for l in range(1, 9):
        for j in range(1, 10):
            pairs = [(Q(j,10),Q(k,9)), (1-Q(j,10),Q(l,9))]
            for n in (1,2,4,8,16):
                check(pairs,n)
                grids += 1
print("Exact two-atom inequality checks:", grids)
print("B | fixed-time step count | shared one-step defect | leaked defect | spread defect")
for B in (4, 6, 8, 10):
    a = Q(1,2**B)
    n = 1//(2*a)
    p = Q(1,B**3)
    leaked = [(p,Q(1,2)),(1-p,a*a)]
    d, e, DN = check(leaked,n)
    assert DN <= p + n*a*a
    dd, ee, sp = check([(Q(1),d)],n)
    assert dd==d and ee==d*d and sp>=n*d/(1+n*d)
    print(B,n,*(f"{float(x):.9g}" for x in (d,DN,sp)),sep=" | ")
