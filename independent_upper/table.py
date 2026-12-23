from fractions import Fraction as F
from math import comb
import sys
Q=2**50
def up(x):return -((-x*Q)//1)
def emit(*a):print(*a)
def coef(*a):
    assert min(a)>=0
    emit(*[up(i) for i in a])
def pois(x,N):
    assert x>=0
    # x may be high when a new band is introduced; tail bound via complement
    s=term=F(1)
    for i in range(1,120):
        term*=x/i;s+=term
    assert x<100
    plo=1/(s+term*x/120/(1-x/121));phi=1/s
    l=[];h=[]
    for k in range(N+1):
        l.append(plo);h.append(phi)
        plo*=x/(k+1);phi*=x/(k+1)
    return [F(int(i*10**60),10**60) for i in l],[F(int(i*10**60)+1,10**60) for i in h]
def kval(x):return 1-x/3 if x<=2 else F(4,3)/x**2
def dn(x):return (x*Q)//1
def grouped(n):
    # Joint projection on the high-band upper/lower half indicators.
    if n==0:
        emit(Q,Q,0,Q,0,Q,0,Q)
        return
    cuts=[0,max(0,round(.5*n-.55*n**.5)),(n+1)//2,min(n+1,round(.5*n+.55*n**.5)+1),n+1]
    for lo,hi in zip(cuts,cuts[1:]):
        counts=sum(comb(n,k) for k in range(lo,hi))
        adj=F(sum((2*k-n)*comb(n,k) for k in range(lo,hi)),n*counts) if counts else F(0)
        emit(dn(F(counts,2**n)),dn(1+adj))
def hidden(v,W):
    # Invisible marks from before the stage start.
    if v==1: return [(F(1),F(0))]+[(F(0),F(0))]*4
    width=min(W,F(80)/(v-1));mu=(v-1)*width
    z=float(mu)
    cuts=[0]+[max(0,round(z+j*z**.5)) for j in [-1.8,-1,-.35,.4,1.6]]
    low,high=pois(mu,cuts[-1])
    result=[]
    for l,h in zip(cuts,cuts[1:]):
        mass=sum(low[l:h])
        if mass<=0:result.append((F(0),F(0)))
        else:
            cond=sum(i*high[i] for i in range(l,h))/mass
            result.append((mass,(mu-cond)*4/(3*W*(W+width))))
    return result
from functools import lru_cache
alts=[F(9,5),F(9,4)]
@lru_cache(None)
def altk(C,x,up=True):
    if x<=C:return 1-x/(1+C)
    U=2**75
    n,d=C.numerator,C.denominator
    y=(C/x)**n
    m=(y.numerator*U**d)//y.denominator
    l,h=0,U
    while h>l+1:
        z=(h+l)//2
        if z**d<=m:l=z
        else:h=z
    assert l**d<=m<h**d
    return F(h if up else l,U)/(1+C)
def alttail(C,x,up=True):
    if x<C:return C-x-(C*C-x*x)/(2*(1+C))+C/(C*C-1)
    return x*altk(C,x,up)/(C-1)
def precompute(R,L,A,ends,nh,jend,lower,drop,step,parts,cap):
    H=nh(0);endm=max(ends)
    emit(A,H,jend,parts,cap)
    for n in range(253):grouped(n)
    def u(i):return L*R**i
    def stage(j):
        s=drop(j);r=lower(j)
        ee=[t for t in ends if t>j-s][:nh(j)]
        return s,r,[u(A-s)]+[u(A+t-j) for t in ee]
    for j in range(jend):
        s,r,high=stage(j); H=len(high)-1; W=high[-1]
        low=u(r);D=high[0];v=R**j
        B=step(j);dt=(1-1/R)/B # stage coordinates
        assert 2*R<D and low<2 and v<45
        emit(j,A-s,r,H,B)
        emit(*[float(t) for t in [low,W]+[u(i) for i in range(A+1)]+high])
        # conditional K of high count in known uniform cells
        coef(*[F(4,3)*R**2/(a*b) for a,b in zip(high,high[1:])])
        # cost on switching to beta, q at last possible arrival
        coef(F(7,3)+F(4,3)*R**2*(v-1/R)/W,1-low/(3*R),low/(3*R))
        for i in range(A-s):coef(kval(u(i+1)/R),kval(u(i)/R)-kval(u(i+1)/R))
        # arrival probabilities, integrate exact conditional times
        pl,ph=pois(W*dt,cap+2)
        for k in range(cap):
            tl=1-sum(ph[:k]);th=1-sum(pl[:k])
            assert tl>0
            # E relative time of next arrival given existence, lower via conditional spacings
            prob=1-sum(pl[:k+1]);endmass=min(F(1),ph[k]/tl)
            go=min(F(1),prob/tl)
            time=(k+1)*(1-sum(ph[:k+2]))/(W*prob)
            coef(endmass,go*dt/(W)) # extra scalar unused
            emit(float(time))
            # expected time subtraction handled by K-scale cost correction or precomputed block table
            for m in range(B):coef(go/W,go/W*(1-m*dt-time))
        # Signals and candidate margin bounds. 
        sig=hidden(v,W)
        for k in range(cap):emit(dn((1-sum(ph[:k+1]))/((1-sum(pl[:k]))*W)))
        def tollalt(q,C):
            # Chord over active cells, exact uniform means in the high groups.
            return [1+C/2+1/(C*C-1)+(v-q)/q*alttail(C,q*W),altk(C,q*low),1-altk(C,q*low,False)]+[altk(C,q*u(i+1)) for i in range(A-s)]+[altk(C,q*u(i))-altk(C,q*u(i+1),False) for i in range(A-s)]+[(alttail(C,q*a)-alttail(C,q*b,False))/(q*(b-a)) for a,b in zip(high,high[1:])]
        for C in alts:coef(*tollalt(1/R,C))
        # chord upper mean beta at index k
        for block in range(B):
            left=1-block*dt;right=left-dt
            for mass,d in sig:
                emit(dn(mass),dn(1+d/(left if d>=0 else right)**2))
            for x,y in zip(high,high[1:]):
                value=F(4,3)*(y-x)/(x*y*(x+y))
                emit(dn(value/left**2),up(value/right**2))
            def toll(q):
                return [F(7,3)+F(4,3)*(v-q)/(q*q*W),1-low*q/3,low*q/3]+[kval(u(i+1)*q) for i in range(A-s)]+[kval(u(i)*q)-kval(u(i+1)*q) for i in range(A-s)]+[F(4,3)/(q*q*a*b) for a,b in zip(high,high[1:])]
            lt=toll(left);rt=toll(right)
            for k in range(cap+1):
                lo= k*(1-sum(ph[:k+1]))/(W*dt*(1-sum(pl[:k])))
                hi= min(F(1),k*(1-sum(pl[:k+1]))/(W*dt*(1-sum(ph[:k]))))
                # E chord of both K endpoints with same conditional time.
                coef(*(max(a+(b-a)*lo,a+(b-a)*hi) for a,b in zip(lt,rt)))
                # Lower mean stop costs, including improvement from within-cell positions
                qm=left-hi*dt
                if k>0:
                    for i in range(r,A-s):
                        for it in range(parts+1):
                            z=u(i)+(u(i+1)-u(i))*F(it,parts)
                            ch=kval(left*z)+(kval(right*z)-kval(left*z))*hi
                            emit(dn(1+qm*z-ch))
                for C in alts:
                    a1,a2=tollalt(left,C),tollalt(right,C)
                    coef(*(max(x+(y-x)*lo,x+(y-x)*hi) for x,y in zip(a1,a2)))
                    if k>0:
                        for i in range(r,A-s):
                            for it in range(parts+1):
                                z=u(i)+(u(i+1)-u(i))*F(it,parts)
                                ch=(1-hi)*altk(C,left*z)+hi*altk(C,right*z)
                                emit(dn(1+qm*z-ch))
                for h in [F(1,4),F(1,2)]:
                    for i in range(A-s):
                        w=u(i+1)-u(i)
                        deriv=min(F(1,3),F(8,3)/(left*u(i+1))**3)
                        b0=2+qm*(u(i)+w*h*(1+deriv))
                        b1=qm*w*(1-h+deriv*(2-h))
                        emit((Q*b0)//1,(Q*b1)//1)
            # Row-based extra lower benefits for higher old points in the opposite intervention
            def expcost(y):
                assert 0<=y<64
                return (250*(1-y/64)**64)//1
            emit(*[expcost(left*t) for t in [u(i+1) for i in range(A-s)]+high[1:]])
        # arrival cell widths and chords
        for i in range(A-s):coef(u(i+1)-u(i),(u(i+1)-u(i))/2)
        for i in range(H):coef(high[i+1]-high[i])
        # cutoff z, accepted cost & expected old positions, rejected on cut bin
        for i in range(r,A-s):
            w=u(i+1)-u(i)
            for k in range(parts+1):
                a=F(k,parts)
                z=u(i)+a*w
                coef(z,z*z/2,z-low,low,w*(1-a),w*(1-a)**2/2)
                for g in range(i):coef(z-u(g+1))
        if j==jend-1:continue
        s2,r2,nex=stage(j+1); H2=len(nex)-1
        alpha=low/(R*u(r2));coef(1-alpha,alpha)
        emit(r2)
        for i in range(r,r2+1):coef(1-u(i+1)/(R*u(r2)),(u(i+1)-u(i))/(R*u(r2)))
        f=(nex[0]*R-high[0])/(high[1]-high[0])
        assert 0<=f<=1
        suffix=[q/R for q in high[1+int(f==1):]]
        assert nex[1:len(suffix)+1]==suffix
        assert H2 in [len(suffix),len(suffix)+1]
        emit(int(f==1),int(H2>len(suffix)),H2,r2,A-s2)
        for n in range(64):coef(*[comb(n,m)*f**m*(1-f)**(n-m) for m in range(n+1)])
        if H2>len(suffix):
            mu=(v*R-1)*(nex[-1]-nex[-2])
            pl,ph=pois(mu,62)
            coef(*ph)
            # tail forced beta, first moment correction P(N>=63)
            coef(max(F(0),1-sum(pl)),mu*(1-sum(pl[:62])))
        emit(float(u(r2)),float(R))
if __name__=='__main__':
    R,L,A,B,J=[int(t) for t in sys.argv[1:6]]
    R,L=F(R,1000),F(L,1000)
    assert 1 < R <= F(6,5)
    topR=R**A*L
    # schedule high expansions, skip after ~2 and ~3.5
    ends=list(map(int,sys.argv[6].split(',')))
    downs=list(map(F,sys.argv[8].split(',')))
    tops=list(map(F,sys.argv[9].split(',')))
    sizes=list(map(int,sys.argv[10].split(',')))
    assert len(sizes)==len(ends)+1 and sizes[0]==int(sys.argv[7])
    def lower(j):return sum(R**j>=v for v in downs)
    def drop(j):return sum(R**j>=v and topR>2*R**(i+2) for i,v in enumerate(tops))
    def nh(j):return sizes[len([i for i in ends if i<=j-drop(j)])]
    precompute(R,L,A,ends,nh,J,lower,drop,lambda j:max(1,B-int(R**j>2)-int(R**j>3)),16,7)
