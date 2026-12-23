"""Finite, rational time and height recursion. Python 3.11+."""
from functools import cache
from fractions import Fraction as Q
from math import comb
if not __debug__: raise RuntimeError('Keep assertions enabled.')
def calculate(m,L,M,D):
    assert min(m,L,M,D)>0
    p=Q(L,M+L)
    @cache
    def step(k,H):
        if not k:return (Q(m),Q(m))
        a,b=step(k-1,H)
        lo,hi=(1-p)*a,(1-p)*b
        n=0
        for i,c in enumerate(H):
            seen=H[:i]+(c+1,)+H[i+1:]
            l,h=step(k-1,seen)
            lo+=p/D*min(1+n+(k-1)*p*i/D,l)
            hi+=p/D*min(1+n+c+(k-1)*p*(i+1)/D,h)
            n+=c
        assert 0<=lo<=hi<=m
        return lo,hi
    l,h=step(M,(0,)*D)
    assert h-l<=comb(M,2)*p*p/D
    size=step.cache_info().currsize
    assert size==comb(M+D+1,D+1)
    return l,h,size

def three():
    from decimal import Decimal as D, localcontext
    with localcontext() as c:
        c.prec=60
        a=(5-D(13).sqrt())/4
        f=lambda z:5*z/2-3*z*z/2+2*z**3/3
        g=lambda z:3*z/2-z**3/12
        r=D(2)/3
        v=a+a*a+f(r)-f(a)+g(D(1))-g(r)
        print('Three observations',str(a)[:18],str(v)[:18])
if __name__=='__main__':
    three()
    for m,L,M,D in [(2,4,2,2),(2,4,4,4),(4,8,6,4),(4,8,8,6),(4,8,8,8)]:
        a,b,s=calculate(m,L,M,D)
        print(m,L,M,D,'states',s,'conditional values',round(float(a),10),round(float(b),10))
        if M==2: print('exact',a,b)
