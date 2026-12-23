"""Integer tables for weighted exponential survival and stop loss, H=m/2."""
from math import factorial
from pathlib import Path
U=10**12
B=10**92
R=40
def ceil(a,b):return (a+b-1)//b
def arctan(k):
    values=[(-1)**j*B//((2*j+1)*k**(2*j+1)) for j in range(100)]
    assert k**201>B
    return sum(values)
pi=16*arctan(5)-4*arctan(239)
def powers(h,i):
    x=(h+2*i)**2;y=R*h*h
    assert x<=y
    s=t=B
    for j in range(1,91):
        t=t*x//(j*y)
        s+=t
    assert factorial(91)>2*B
    return B*B//(s+5000),ceil(B*B,s)
def table(h):
    a=h*R//8
    z=(h+26)*R
    n=max(2,2*h)
    p=[0]*(z+1);m=p.copy();q=p.copy();l=p.copy()
    for i in range(n+2):
        lo,hi=powers(h,i)
        v=4*factorial(h+i-1)*B
        d=(h+2*i)*factorial(i)
        k=h//2
        if h%2:
            d*=factorial(2*k)**2
            v*=B*16**k*factorial(k)**2
            dl,du=d*(pi-2500),d*(pi+2500)
        else:
            dl=du=d*factorial(k-1)**2
        t=ceil(v,dl) if i%2==0 else -(v//du)
        b=v//du if i%2==0 else -ceil(v,dl)
        for j in range(1,z+1):
            if i<=n:t=ceil(t*(hi if i%2==0 else lo),B)
            b=b*(lo if i%2==0 else hi)//B
            if j>=a:
                if i<=n:
                    p[j]+=t
                    m[j]+=ceil(t*h*h,(h+2*i)**2)
                q[j]+=b
                l[j]+=b*h*h//(h+2*i)**2
    m[0]=sum(ceil(B*h*h,(h+2*i)**2) for i in range(48))+ceil(B*h*h,2*(96-1+h))
    p[0]=q[0]=B
    for j in range(1,a):
        p[j]=B
        m[j]=ceil(m[0]*(a-j)+m[a]*j,a)
    for j in range(z+1):
        assert 0<p[j] and 0<m[j]
        yield min(U,ceil(p[j]*U,B)),ceil(min(m[j],m[0])*U,B),max(0,q[j]*U//B),max(0,l[j]*U//B)
if __name__=='__main__':
    with open('cloud.txt','w') as f:
        for h in list(range(2,65,2))+list(range(3,20,2)):
            row=list(table(h))
            print(h,len(row),file=f)
            for p,m,q,l in row:print(p,m,q,l,file=f)
