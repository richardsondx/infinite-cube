"""Exact arithmetic for the infinite graph; floating display is not a state label."""
from fractions import Fraction as F
from math import atan, pi
import json
from itertools import product

def shift(x,h):
    return tuple(a+b for a,b in zip(x,h))

def graph_energy(f):
    norm=sum((v*v for v in f.values()),F(0))
    energy=F(0)
    for i in range(3):
        e=tuple(int(j==i) for j in range(3))
        minus=tuple(-x for x in e)
        starts=set(f)|{shift(x,minus) for x in f}
        energy+=sum(((f.get(shift(x,e),F(0))-f.get(x,F(0)))**2 for x in starts),F(0))
    return norm,energy

if __name__=='__main__':
    f={x:F((2*x[0]-x[1]+3*x[2]+1),17+sum(x)) for x in product(range(3),repeat=3)}
    n,h=graph_energy(f)
    rows=[]
    for coord in ([1,0,0],[1,1,0],[1,1,1]):
        for radius in (10,10**6,10**18,10**100):
            off=tuple(radius*x for x in coord)
            norm,energy=graph_energy({shift(x,off):v for x,v in f.items()})
            assert (norm,energy)==(n,h)
            rows.append(dict(center=[str(x) for x in off],
                             display=[2/pi*atan(x) for x in off],
                             norm_squared=str(norm),
                             squared_energy_form=str(energy)))
    print(json.dumps(rows,indent=2))
