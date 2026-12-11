from fractions import Fraction as F
from math import prod
r=[F(i+1,32) for i in range(9)]
R=F(31,32)
w=[F(1,18)]*9
L=[prod((R-y)/(x-y) for j,y in enumerate(r) if j!=i) for i,x in enumerate(r)]
eps=min([F(1,100)]+[wi/(2*li) for wi,li in zip(w,L) if li>0])
mu=dict(zip(r,w));mu[F(1)]=F(1,2)
nu={x:wi-eps*li for x,wi,li in zip(r,w,L)};nu[F(1)]=F(1,2);nu[R]=eps
assert all(wi>0 for wi in nu.values())
def zk(mu,n):return sum(wi*x**n for x,wi in mu.items())
assert all(zk(mu,n)==zk(nu,n) for n in range(9))
assert zk(mu,9)!=zk(nu,9)
def det(mu,n):
 z=[zk(mu,n+i) for i in range(3)]
 ans=z[0]*z[2]-z[1]**2
 sm=sum(wx*wy*(x*y)**n*(x-y)**2 for x,wx in mu.items() for y,wy in mu.items() if x<y)
 assert ans==sm and ans>0
 return ans/z[0]**2
import json
print(json.dumps({'identical_return_moments':list(range(9)), 'first_distinguishing_moment':9, 'slow_ratios':[str(max(x for x in m if x<1)) for m in (mu,nu)],'hidden_weight':str(eps),'determinant_roots_at_4096':[float(det(m,4096).numerator.bit_length()-det(m,4096).denominator.bit_length())/4096 for m in (mu,nu)],'root_field':'base-2 log estimates, integer bit lengths'},indent=2))
