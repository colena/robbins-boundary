"""Projection, sensitivity and Poisson lower sums for the pooled upper certificate.
Use Python 3.10 or newer. All comparisons use integers and rational numbers.
The values reported by sinana are inputs. The integer tables are not rerun.
"""
from fractions import Fraction as F
from math import factorial, comb, ceil

U_STAR = F(5989735342553334450123580560187728, 2**111)
B,EPS,R,L=map(F,('1.6798216572','.016','1.135','1.51'))
COUNT=[7,10,12,18,20,21,22]
GRID=800
BASE=10**11
PROB=10**45


def down(x,scale=10**18):
    return F(int(x*scale),scale)


def exp_up(x,n=48):
    assert 0<=x<n+2
    term=total=F(1)
    for i in range(1,n+1):
        term*=x/i
        total+=term
    return total+term*x/(n+1)/(1-x/(n+2))


def exp_neg_upper(x):
    return 1/sum(x**i/factorial(i) for i in range(35))


def K(x):
    return 1-x/3 if x<=2 else F(4,3)/x**2


def slopes():
    assert 1/exp_up(F('2.496'))>2*EPS
    low=B-EPS
    rows=[]
    # A piecewise lower envelope in the tested coordinate.
    q=F(1)
    for i in range(167,251):
        x=min(F(i,100),F('2.496'))
        # Minimise the bound from future ranks separately from the fresh value.
        penalty=F(3,2)*EPS
        mlo,mhi=F(0),F(1)
        for _ in range(25):
            z=(mlo+mhi)/2
            if 1-2*z*(x+penalty)-(2*x-1)*z**2>0: mlo=z
            else: mhi=z
        m=max((F('2.300215815278')-x-penalty)/x,mlo)
        E=down(1/exp_up(x))
        assert E>2*EPS
        val=lambda M: E-penalty+sum((1/F(j)+E)*(low*M)**j for j in range(1,10))
        mm=min(m,F('.999')/low)
        if val(mm)>1:
            lo=F(0)
            hi=mm
            for _ in range(17):
                mid=(hi+lo)/2
                if val(mid)<=1: lo=mid
                else: hi=mid
            extra=down(val(lo))*(m-lo)
            mm=lo
        else:
            extra=0
        q=min(q,down(extra+mm*(E-penalty+
                sum((1/F(j)+E)*(low*mm)**j/(j+1) for j in range(1,10)))))
        low=x
        rows.append((x-EPS,1+q))
    return [(c,rate) for c,rate in rows[::-1] if c>F(7,4)]


def projection(h,r,a):
    # Project the cubic onto the constants under a polynomial density.
    w=[(-r)**k/factorial(k) for k in range(6)]
    v=[F(1),a,a*a]
    def moment(i):
        return sum(val*(F(1,h+k+i+1)-a/(h+k+i+2)) for k,val in enumerate(w))
    m0=moment(0)
    m1=sum(z*moment(i+1) for i,z in enumerate(v))
    m2=sum(z*u*moment(i+j+2) for i,z in enumerate(v) for j,u in enumerate(v))
    center=m1/m0
    assert F(7,4)*a*max(center,sum(v)-center)<=EPS
    return down(12*(m2-m1*center))


def distribution(s,t,D,W):
    # Round every jump below normalized height 25 upwards.
    # Compound Poisson probabilities are computed downwards.
    m=GRID
    r=1-t
    rates=[0]*(m+1)
    for length,start in [(s,D*r),(t-s,W*r)]:
        assert F('2.5')<start<25
        step=(25-start)/900
        lam=ceil(BASE*length*step/r)
        for i in range(900):
            rates[ceil(m*K(start+i*step))]+=lam
    total=F(sum(rates),BASE)
    p=[int(PROB/exp_up(total,100))]
    sparse=[(i,i*z) for i,z in enumerate(rates) if z]
    for n in range(1,m+1):
        p.append(sum(z*p[n-i] for i,z in sparse if i<=n)//(n*BASE))
    assert sum(p)<=PROB
    # Integer lower Cantelli probabilities at each threshold.
    scale=10**8
    mu=ceil(m*scale*4*t/(3*r*25))
    var=ceil((m*scale)**2*16*t/(27*r*25**3))
    mu0=F(4,3)*(s/D+(t-s)/W)/r**2
    var0=F(16,27)*(s/D**3+(t-s)/W**3)/r**4
    def good(x):
        diff=int(max(0,x)*m*scale)-mu
        val=0
        for pi in p:
            if diff<=0:break
            val+=pi*diff**2//(var+diff**2)
            diff-=scale
        g0=max(0,x-mu0)**2
        return max(down(g0/(var0+g0)),down(F(val,PROB)))
    return good


def windows(i):
    return L*R**(18 if i<3 else 22)


def small(i):
    assert F((2**59+22*10**9-1)//(22*10**9),25*2**59)<F(2,10**12)
    return F(2,10**12)


def exits(j,D,s,p):
    # Bound the number of high points independently of points below D.
    ordinary=F(0)
    tail=F(0)
    for i in range(j+1):
        v=(windows(i)-D)*min(s,1-R**(-i-1))
        n=COUNT[i]
        assert 0<=v<n+2 and n+2<96
        tail+=down(exp_neg_upper(v)*v**(n+1)/factorial(n+1)/(1-v/(n+2)))+F(1,10**18)
        ordinary+=200*256*comb(n+4,4)*small(i)
    block=70*F('.3')**7/factorial(7)
    new=256*comb(COUNT[j]+5,4)*small(j)
    return p*max(0,1-tail),ordinary,block,new


def timing():
    if not __debug__: raise RuntimeError('Keep assertions enabled')
    assert 1/exp_neg_upper(F('1.65')) > 1 # sanity check of the denominator
    assert (1-1/exp_up(F('1.65')))/F('1.65') < F(1,2)
    levels=slopes()
    assert levels[0][0]==F('2.48')
    base=levels[0][1]
    total=[F(0)]*4
    debt=F(0)
    for j in range(7):
        D=L*R**(5+j)
        W=windows(j)
        delta=R**(-j)*(1-1/R)/10
        r=W*delta
        assert 0<r<F('.3')
        amount=[F(0)]*4
        for k in range(10):
            s=1-R**(-j)+k*delta
            t=s+delta
            a=delta/(1-s)
            assert (1-t)*D>F('2.5')
            p=down(1/exp_up(s*D))
            mass,ordinary,block,new=exits(j,D,s,p)
            factor=B**2*a**3/24
            f0=factor*projection(0,r,a)
            f1=factor*projection(1,r,a)
            good=distribution(s,t,D,W)
            H=lambda c:c-F(4,3)-K(c)
            def capped(z):
                return max(0,p*good(z)-(p-mass)-ordinary-block)
            subtotal=previous=F(0)
            for c,rate in levels:
                assert rate>=previous
                subtotal+=(rate-previous)*capped(H(c))
                previous=rate
            amount[0]+=down(f0*subtotal)
            # Higher minimum cutoff if a mark lies nearby in the high band.
            # Use the nested events that a point lies in [D,y] before s.
            residual=F(0)
            for u in range(12,0,-1):
                y=D+F(u,4)
                bump=down(F(2,3)/exp_up(y*(1-s)))
                rate=(1+bump/B)**2-1
                assert rate>=residual and B+bump<F('1.75')
                mass1=max(0,capped(H(levels[0][0]))-p*exp_neg_upper(s*(y-D)))
                amount[3]+=down(f0*base*(rate-residual)*mass1)
                residual=rate
            outside=96
            y=[D+i*(W-D)/outside for i in range(outside)]
            ave=sum(good(H(levels[0][0])-K((1-t)*v)) for v in y)/outside
            second=delta*(W-D)*(p*ave-(p-mass)-ordinary-block)-new/(1-r/2)
            amount[1]+=down(f1*base*max(0,second))
            inside=240
            l=(2+EPS)/(1-t)
            step=(D-l)/inside
            one=F(0)
            for i in range(inside):
                v=(1-t)*(l+i*step)
                c=min(levels[0][0],v-EPS)
                one+=good(H(c)-K(v))
            one=s*step*(p*one-inside*(p-mass))-5*ordinary-block
            amount[2]+=down(f0*base*max(0,one))
            debt+=f0*base/EPS
        total=[x+y for x,y in zip(total,amount)]
        print('stage',j,[float(x*10**6) for x in amount],flush=True)
    loss=sum(total)/(1+debt)
    print('Totals times one million',list(map(lambda x:float(x*10**6),total)))
    print('Denominator',float(1+debt),'loss',float(loss),'upper',float(U_STAR-loss))
    assert loss>F("0.000006357808") and U_STAR-loss<F("2.307155773228")
    assert 1+debt<F("1.00102441")
    assert all(v*10**6>F(d) for v,d in zip(total,["5.52474243",".22948486",".56372263",".04637106"]))
    return loss

if __name__=='__main__':
    timing()
