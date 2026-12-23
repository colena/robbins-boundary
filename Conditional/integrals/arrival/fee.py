"""Additional terminal allowance from report and rank tables."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,factorial
import sys
if not __debug__:raise RuntimeError("Enable assertions")
D=10**12
v=[int(s.split()[1]) for s in Path("tprice.txt").read_text().splitlines()]
assert len(v)==21 and min(v)>=0 and all(y>=x for x,y in zip(v,v[1:]))
def bill(j):
 if j>=20*16:return v[20]+ceil(F((j-320)*D,16)*(F(369,1000)-F(1,3)))
 q,r=divmod(j,16)
 return ceil(F((16-r)*v[q]+r*v[q+1],16))
def expup(x):
 return 1/sum(x**i/factorial(i) for i in range(64))
W=F(72,100);r=1-W;z=F(174,100)
lam=W*(2/r-z);rates=[W*max(F(0),F(k,16)-max(r*z,F(k-1,16)))/r for k in range(1,33)]
assert sum(rates)==lam
Q=10**40
# Compound-Poisson recursion, then use N times largest jump to cover the tail.
b=[ceil(expup(lam)*Q)]
for j in range(1,1025):
 b.append(ceil(sum(k*m*b[j-k] for k,m in enumerate(rates[:j],1))/j))
assert sum(b)>=Q-10**24
for T in (0,5,6,7,8):
 fee=sum(p*max(0,bill(j)-v[T]) for j,p in enumerate(b))
 # Lattice index over 1024 implies N>=33. For N>=33 benefit increase bounded by n*0.1.
 rest=F(D,10)*lam*lam**32/factorial(32)
 rem=ceil(expup(W*z)*(F(fee,Q)+rest))
 print(T,v[T],rem)
 if T==6:assert (v[T],rem)==(19451141842,2489327263)
