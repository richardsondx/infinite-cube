import math
from fractions import Fraction as Q
import itertools
from loop_echo import trace


def binary(mask):
    if type(mask) is not int or not 0 <= mask <= 15:
        raise ValueError("Use a four-bit mask")
    # Last two faces are the opposite caps. All 32 even sign patterns.
    rows=[]
    for sides in itertools.product((-1,1),repeat=4):
        for f in [-1,1]:
            g=f*math.prod(sides)
            w=3**((f==1)+(g==1)+sum(x==1 and mask>>j&1 for j,x in enumerate(sides)))
            rows.append((w,f,g,dict(enumerate(sides))))
    records=trace(rows,range(4))
    v=records[0]['total']
    assert v==(Q(1,2)**4*(1-Q(1,2)**2)**2/(1+Q(1,2)**6)**2 if mask==15 else 0)
    return [str(r['residual']) for r in records]
