"""Certified extra dense-history and large-height credits, units 1e-12."""
from fractions import Fraction as F
from math import isqrt,ceil,factorial
from pathlib import Path
from functools import lru_cache
import sys, os
os.chdir(Path(__file__).resolve().parent)
if not __debug__:raise RuntimeError('Assertions required')
from energy import U,surv
M=24;Q=10**5; P=10**20
def K(x):return 1-x/3 if x<=2 else 4/(3*x*x)
def H(x):return K(x)-1+x/3
def I(x):return -4/(3*x)-x+x*x/6
def negexp(x,N=32):
    assert 0<=x<N+2
    t=sum(x**i/factorial(i) for i in range(N+1))
    return 1/(t+x**(N+1)/factorial(N+1)/(1-x/(N+2))),1/t
def design():
    actions=[]
    for iz in range(102,131):
        z=F(iz,50)
        _,up=negexp(z-2)
        k=ceil(U*(1-(3-up)/z))
        r=F(k,U)
        assert 0<r<=1-up*z*z/4
        R=(1+z)/2+up*(F(5,6)+(z-2)/3)
        entries=[]
        for ix in range(94,131):
            a=F(ix-1,50);b=F(ix,50)
            d=min(r*(F(4,3)+K(b)-b),F(7,3)-R+ (H(a)-r*b/3 if b<=z else r*K(b)))
            f=r*(2-max(z,b))
            for j in range(max(ix,100),iz):
                x=F(j,50);y=F(j+1,50)
                if (1-r)*H(y)<=r:f+=(1-r)*(I(y)-I(x))
                else:f+=min(r,(1-r)*H(x))*(y-x)
            assert f<=0
            entries.append((int(d*U//1),int(f*U//1)))
        actions.append((k,entries))
    return actions

@lru_cache(None)
def widths(j):
    # K in [j/M,(j+1)/M) and physical height >=2.6
    n=10**8
    left=max(13*n//5,isqrt(4*M*n*n//(3*(j+1)))+1)
    right=isqrt(4*M*n*n//(3*j))
    return F(max(0,right-left),n)
def rates(l):
    low=[];high=[]
    for j in range(1,2*M//3):
        x=F(3*(2*j-1),2*M)
        low.append(max(0,int(Q*F(3,M)*(l-max(1,F('1.86')/x)))))
    for j in range(1,6):high.append(int(Q*(l-1)*widths(j)))
    return low,high
def compound(rates):
    c=[(i+1,(i+1)*r) for i,r in enumerate(rates) if r]
    mu=sum(rates)
    mean=sum(w for j,w in c)
    # Lower mass via positive recurrence with extra initial digits.
    scale=10**(40+ceil(F(mu,2*Q)))
    assert mu<1024*Q
    t=F(mu,1024*Q)
    b=int(negexp(t,26)[0]*scale)
    for unused in range(10):b=b*b//scale
    assert b>10**35
    a=[b]
    for i in range(1,mean//Q+1250):
        a.append(sum(w*a[i-j] for j,w in c if j<=i)//(i*Q))
    m=[x*P//scale for x in a]
    assert sum(m)<=P
    return m,mean
def distribution(l):
    (n,cn),(p,cp)=map(compound,rates(l))
    # Exact convolution by base-2^144 digits, no carries since P^2 < 2^144
    pack=lambda a:int.from_bytes(b''.join(x.to_bytes(18,'little') for x in a),'little')
    d=pack(n[::-1])*pack(p)
    buf=d.to_bytes(18*(len(n)+len(p)-1),'little')
    w=[int.from_bytes(buf[i:i+18],'little') for i in range(0,len(buf),18)]
    assert sum(w)==sum(n)*sum(p)
    return w,(len(n)-1)*Q+cp-cn
def value(l,h,A):
    w,center=distribution(l)
    d=F('1.74')**2+F('1.86')**2*(l-2)
    offset=(d/(6*l)*M*Q)//1-center
    # Projected centred noise plus lower bound on D_1(l)/3.
    xvalues=[j*Q+offset for j in range(len(w))]
    m=M*Q;score=0
    for ix in range(37):
        rows=[]
        for k,values in A:
            a,f=values[ix]
            b=a*m+f*h.numerator*m//h.denominator-f*m
            rows.append((k,b))
        assert all(rows[i][0]<rows[i+1][0] for i in range(len(rows)-1))
        # Upper envelope of affine lines in xvalues.
        starts=[-10**15];lines=[(0,0)]
        for k,b in rows:
            while True:
                a,t=lines[-1]
                z=-((b-t)//(k-a))
                if z>starts[-1]:break
                lines.pop();starts.pop()
            lines.append((k,b));starts.append(z)
        j=1
        for x,prob in zip(xvalues,w):
            if not prob or x<starts[1]:continue
            while j+1<len(lines) and starts[j+1]<=x:j+=1
            k,b=lines[j]
            score+=prob*(k*x+b)
    return score//(50*m*P**2)
def main():
    A=design()
    units=F(0);charge=0;cnt=0
    rows=[]
    for line in Path('energy.txt').read_text().splitlines():
        a,b,c,e,keep=map(int,line.split())
        if a<16*U:continue
        assert keep==1 and e<=c
        l=F(a,U);h=F(b,U)
        delta=value(l,h,A)
        weight=F((surv(l)-surv(h)-1)*100,186*U)
        assert 0<=delta*weight<e
        charge+=e;units+=weight*delta;cnt+=1
        rows.append((a,b,e,delta,(weight*delta)//1))
        if cnt in (64,104,144):print('Through',h,charge,int(units),flush=True)
    assert charge==539926589 and cnt==144
    lines=''.join(' '.join(map(str,r))+'\n' for r in rows)
    assert lines==Path('dense.txt').read_text()
    print('Dense credit',int(units))
    print('New dense ceiling',charge-int(units))
if __name__=='__main__':main()
