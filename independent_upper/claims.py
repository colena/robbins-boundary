"""Additional rejection credit. Requires V >= 2.29562 and the six singleton floors in the paper."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
import sys
P=1<<59
S=10**12
def down(x):
    return int(x*S)
def upper(x):
    return -(-x*S//1)
def expd(x):
    # alternating series to degree 15.
    assert x<4
    return sum((-x)**k/factorial(k) for k in range(16))
def bounds(spec):
    R,L,A,B,J=[int(t) for t in spec[:5]]
    R,L=F(R,1000),F(L,1000)
    ends=list(map(int,spec[5].split(',')))
    downs=list(map(F,spec[7].split(',')))
    tops=list(map(F,spec[8].split(',')))
    sizes=list(map(int,spec[9].split(',')))
    def u(i):return L*R**i
    for j in range(J):
        v=R**j
        r=sum(v>=z for z in downs)
        s=sum(v>=z and u(A)>2*R**(i+2) for i,z in enumerate(tops))
        h=sizes[sum(i<=j-s for i in ends)]
        e=[i for i in ends if i>j-s][:h]
        W=u(A+e[-1]-j)
        b=max(1,B-int(v>2)-int(v>3))
        dt=(1-1/R)/b
        yield (W,b,dt,dict((i,(u(i),u(i+1))) for i in range(r,A-s)))
@lru_cache(None)
def prob(W,dt,k):
    x=W*dt
    assert x<2
    vk=F(1)
    sm=F(0)
    for i in range(1,17):
        vk*=x/(k+i);sm+=vk
    return F(down(sm/(1+sm)/W),S)
# These prices must be independently established.
pts=[(160,2697731),(166,2677724),(172,2658479),(178,2639958),(184,2622119),(190,2604923)]
def jlo(x):
    # Monotone 1-Lipschitz. Also j derivative magnitude <= 1/2 on [1.60,infinity).
    return max(v*10**6-max(0,(x-a*(S//100)+1)//2) for a,v in pts)
def extra_pair():
    # Residual charge for the SECOND old point, in addition to its no-hit toll.
    # Time step 1/80, height step 1/100, W=6.
    I,J,W=80,100,600
    B=I*J
    def zbase(m):
        assert 0<=m<16*B
        # (1-m/(B*2^20))^(2^20), rounded down
        v=10**24
        a=v-m*v//(B*(1<<20))-1
        for _ in range(20):
            a=(a*a)//v
        return a*S//v
    def zupper(m):
        v=10**24
        a=v+m*v//(B*(1<<20))
        for _ in range(20):
            a=(a*a)//v
        return (S*v+a-1)//a
    z=[zbase(m) for m in range(I*W+1)]
    price={}
    best=0
    for p in range(280,124,-1):
        # cum[y] sums charges from earlier rows with height right end <=y
        cum=[0]*(W+1)
        total=0
        for i in range(1,I+1):
            cap=S-zupper((i-1)*p)
            fresh=max(2295620*10**6+z[i*p],jlo((i*p*S+B-1)//B))
            cur=0
            for y in range(p+1,W+1):
                margin=fresh+z[i*y]-2*S-(i*y*S+B-1)//B
                budget=(cap*B-cum[W]-cur)//(B+1)
                h=max(0,min(margin,budget))
                if h:
                    total+=h*z[(I-i+1)*y]
                cur+=h
                cum[y]+=cur
            assert cum[W] <= cap*B
        charge=total//(B*S)
        best=max(best,z[I*p]+charge)
        price[p]=best
        if p in (150,170,190,220,250):
            print("point index",p,"additional toll",charge,"total toll envelope",best)
    return price
def compute(spec,evac='evac.log'):
    rows=Path(evac).read_text().splitlines()
    e,cost=map(int,rows[-1].split()[1:])
    assert rows[-1].split()[0]=='total' and 0<=e<P//1000
    tables=list(bounds(spec))
    mx=min(5,len(tables))
    values={}
    for line in rows[:-1]:
        j,l,k,i,f,c,x,y,*rest=line.split()
        j,l,k,i,f,c,x,y=map(int,(j,l,k,i,f,c,x,y))
        W,b,dt,info=tables[j]
        a,z=info[i]
        assert abs(float(rest[0])-a)<1e-9 and abs(float(rest[1])-z)<1e-9
        assert abs(float(rest[3])-W)<1e-9 and b==int(rest[4])
        assert 0<=k<=6 and 0<=l<b and 0<=c<=30 and f in (0,1)
        tau=prob(W,dt,k)
        assert y>=tau*(z-a)*(1<<50)
        val=max(0,x-e)*tau/P
        key=j,l,i,f,c
        values[key]=values.get(key,F(0))+val
    s=F(0)
    pair=extra_pair()
    K=256
    caps={}
    def cdf(y,c):
        return (y*y-max(0,y-c)**2/(1-c))/(2*c)
    factors={}
    for f in [0,1]:
        cmax=1-F(1,16-8*f)
        factors[f]=[cdf(F(h+1,K),cmax)-cdf(F(h,K),cmax) for h in range(K)]
    for j in range(mx-1,-1,-1):
        W,b,dt,info=tables[j]
        old=s
        for l in range(b-1,-1,-1):
            q=1-l*dt
            for i,(a,z) in info.items():
                # Maximum possible future sum of claims in earlier physical cells.
                future=0
                for jj in range(j,mx):
                    _,bj,dtj,jinfo=tables[jj]
                    for ll in range(l if j==jj else 0,bj):
                        future+=max([0]+[caps[jj,ll,ii] for ii in jinfo if ii<i-(jj-j)])
                cap=0
                for f in [0,1]:
                    w=(z-a)/(1+f)
                    left=upper(q*(z-w))
                    width=upper(q*w/K)
                    p=max(down(expd(q*z)),pair[-(-100*q*z//1)])
                    lo=[jlo(left+h*width)+p-S-left-h*width-future for h in range(1,K+1)]
                    for c in range(31):
                        if c<30 and (j,l,i,f,c) not in values:continue
                        gd=[max(0,k+c*(S//250)) for k in lo]
                        if c==30:
                            cap=max(cap,-(-dt*w*sum(gd)//K))
                        if not gd[0] or (j,l,i,f,c) not in values:continue
                        avg=sum(a*b for a,b in zip(gd,factors[f]))/S
                        s+=values[j,l,i,f,c]*w*avg
                caps[j,l,i]=cap
        print('stage',j,'saving',float(s-old))
    return s,F(cost,P)-s
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    s,u=compute(sys.argv[1:])
    saved=down(s)
    bound=s+u-F(saved,S)
    assert saved==10222460
    assert s+u==F(1330461842986425670,P)
    assert bound==F(32481834720201261678357687,14073748835532800000000000)
    assert bound<F(2307973170460,S)
    print('saved',saved,'up',upper(bound),'units 10^-12')
