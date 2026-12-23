"""Recompute the exact outer sums from the recorded cell charges."""
from fractions import Fraction as F
from pathlib import Path
import os
from check import U,bands,surv
os.chdir(Path(__file__).resolve().parent)
assert __debug__
def total(part):
    rows=iter(Path(part+'cells.txt').read_text().splitlines())
    ans=0
    for j,u in enumerate([1,2,4,8,16,32,64]):
        n={'late':[200,200,100,80,64,40,40],'early':[200,200,200,128,80,64,40]}[part][j]
        charge=F(0)
        for k in range(n):
            a,b,z,d=map(int,next(rows).split())
            l,h=F(a,U),F(b,U)
            assert l==u+F(k*u,n) and h==l+F(u,n) and d>=0
            assert z==[p for t,p in bands if t<=l][-1]*U//100
            charge+=F((surv(l)-surv(h)+1)*d,z)
        t=charge.__ceil__()
        ans+=t
        print(part,u,t)
    assert next(rows,None) is None
    return ans
early,late=total('early'),total('late')
assert early==7639408066 and late==25585708544
bound=F(7,3)-F(early+late,U)-F(surv(F(128))+1,U)*F('.101')-F('.000001')
assert bound>F('2.3000946165')>F('2.300')
print('late and early units',late,early)
print('lower comparison',float(bound))
