from pathlib import Path
root=Path("../shared")
import numpy as np
from fractions import Fraction as F
from itertools import product
from math import prod,ceil,factorial
import sys
def read(p):return [list(map(int,line.split())) for line in Path(p).read_text().splitlines()]
U=10**12; Q=10**16;Z=10**24
r=F(7,25); rate=(1-r)/r
edges=[F(i,100) for i in (200,218,250,290,345,410,520,700,1000)]
caps=[2,2,2,3,3,3,4,4]
def down(x):return x.numerator//x.denominator
def ups(x):return ceil(U*x)
def cells(x,n):
    # Directed exp(-x) from the degree 72 sum and a geometric tail.
    assert 0<x<=9
    a=sum(x**k/factorial(k) for k in range(73))
    b=a+x**73/factorial(73)/(1-x/74)
    L=F(down(Z/b),Z);H=F(ceil(Z/a),Z)
    p=[x**i/factorial(i) for i in range(n)]
    lo=1-H*sum(p);hi=1-L*sum(p)
    assert lo>0
    ans=[(down(t*L*Z),ceil(t*H*Z),i*U) for i,t in enumerate(p)]
    ans.append((down(Z*lo),ceil(Z*hi),ups(x*(1+H*p[-1]/lo))))
    return ans
ends=[F(i,100) for i in (200,250,310,410,600,900,1400)]
"""Independent lower cost LP certificate and resulting upper loss, in 10^-12."""

def lower(rate):
    def row(c,slope,tail):
        return [ups(slope),down(U*(c+rate*tail(edges[-1]))),down(U*tail(ends[-1]))]+[down(U*(tail(a)-tail(b))/(b-a)) for a,b in zip(ends,ends[1:])]+[down(U*(tail(a)-tail(b))/(b-a)) for a,b in zip(edges,edges[1:])]
    yield row(F(7,3),F(1,3),lambda q:F(4,3)/q)
    for name in ['conditional.txt','plans.txt','deep.txt']:
        for z,k,c,C,b,B,*w in read(root/name):
            if z not in [2*U,21*U//10,22*U//10,235*U//100]:continue
            pts=[(F(x,Q),F(y,Q),F(h,Q)) for x,y,h in zip(w[::3],w[1::3],w[2::3])]
            def tail(x):
                return F(b,Q)*(2/r-x+r*x*x/6 if r*x<=2 else 4/(3*r*r*x))+sum(p*max(0,i-x)**2/(2*i) for i,p,q in pts)
            yield row(F(c,Q),sum(q/i for i,p,q in pts)+F(B,Q)*r/3,tail)
def table():
    rate=F(18,7)
    policy=list(lower(rate))
    n=6
    rows=[]
    for a,b,k in zip(edges,edges[1:],caps):
        x=rate*(b-a)
        w=cells(x,k)
        l,h,mu=w[-1]
        d=down(U*x*(1+F(w[-2][0],h)))
        assert k*U<=d<=mu
        w[-1]=l,h,d
        rows.append(w)
    S=Z**len(rows)
    sig=list(product(*[range(len(t)) for t in rows]))
    pr=[prod(r[i][0] for r,i in zip(rows,s)) for s in sig]
    hi=[prod(r[i][1] for r,i in zip(rows,s)) for s in sig]
    assert sum(pr)<=S<=sum(hi)
    ix=np.array(sig,dtype=np.int64).T
    cost=np.array([q[1] for q in policy],dtype=np.int64)[None,:]
    for j,w in enumerate(rows):
        bills=[[m*q[j+3+n]//U for q in policy] for l,u,m in w]
        assert min(min(v) for v in bills)>=0 and max(max(v) for v in bills)<100*U
        cost=cost+np.array(bills,dtype=np.int64)[ix[j]]
    assert np.min(cost)>0 and np.max(cost)<1000*U
    slopes=[r[0] for r in policy]
    base=U*(F(7,3)+rate*F(2,3))
    rows=[]
    for t in range(0,21):
       a=max(4781,t*1000)
       v=(cost+np.array([down(-F(a*r[0],1000)) for r in policy],dtype=np.int64)).min(axis=1)
       gross=sum(x*(p if x>=0 else q) for x,p,q in zip(v.tolist(),pr,hi))
       dual=ceil(base-F(gross,S)-F(a*U,3000))
       print(t,dual,flush=True)
table()
