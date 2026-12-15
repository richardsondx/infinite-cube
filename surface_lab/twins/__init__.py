import math
from fractions import Fraction as Q
import itertools
from loop_echo import trace


def twins():
    # Binary analogue of a perturbation invisible to all strict projections.
    counts={}
    for sign in (-1,1):
        rows=[]
        for x in itertools.product((-1,1),repeat=8):
            f,g=math.prod(x[:4]),math.prod(x[4:])
            weight=2+sign*f*g
            rows.append((weight,f,g,{}))
            for i in range(8):
                key=(i,x[:i]+x[i+1:])
                counts[key]=counts.get(key,0)+sign*weight
        assert trace(rows,[])[0]['total']==Q(sign,2)
    assert not any(counts.values())
    return len(counts)
