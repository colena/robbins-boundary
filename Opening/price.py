"""Price the initial old mark at p=1.6795. No input charge tables.
Requires V >= 2.300094 and the independently computed singleton floors
in the dictionary bench, each in units 10^-6. Run with assertions enabled.
"""
from fractions import Fraction as F
from subprocess import check_output
from pathlib import Path
from math import factorial
assert __debug__

bench={160:2697731,166:2677724,172:2658479,178:2639958,184:2622119,190:2604923}
U=10**12
bands=[(F(i,32),b) for i,b in [(32,0),(40,156),(44,163),(56,170),(64,178),(96,185),(128,190),(4096,187)]]
W=F(5,4)
def expm(x):
    cur=tot=F(1)
    for j in range(1,30):
        cur*=-x/j
        tot+=cur
    return tot
def surv(v,p):
    base=expm(p*(1-1/min(v,W)))
    s=F(1)
    for (a,b),(h,_) in zip(bands[1:],bands[2:]):
        if a<v:s*=(a/min(h,v))**b
    z=s.numerator*U**100//s.denominator
    l,r=0,U+1
    while l+1<r:
        mid=(l+r)//2
        if mid**100<=z:l=mid
        else:r=mid
    return int(l*base)
def check_buckets():
    # Positive Taylor sum and a geometric tail for exp(x), then reciprocate.
    def box(x):
        z=sum(x**j/factorial(j) for j in range(60))
        return 1/(z+x**60/factorial(60)/(1-x/61)),1/z
    marks=list(map(F,['0','0.5','1','2','3','5']))
    weights=[393469340289,238651218543,232544157936,85548214870,43049121370,6737947001]
    means=[229252958733,729252958733,1418023293132,2418023293132,3686964714502,6000000000001]
    for i,a in enumerate(marks):
        if i==5:
            p=box(a)[1]; m=a+1
        else:
            b=marks[i+1]
            p=box(a)[1]-box(b)[0]
            e=box(b-a)[0]
            m=a+1-(b-a)*e/(1-e)
        assert p*U<=weights[i] and m*U<=means[i]
    src=Path('certified.cpp').read_text()
    assert all(','.join(map(str,z)) in src for z in [weights,means])
    return True


def one(typ,c,n,f,p):
    tot=F(0)
    for u in (1,2,4,8,16,32,64):
        if typ and u>=32:break
        nn=max((max(n,400) if not typ and u<=4 else n)//(2 if u>=4 else 1)//(2 if u>=16 else 1),8)
        d=F(u,nn)
        assert U*d % 1==0
        data=str(int(p*U))+' '+str(2658479*10**6)+' 7\n'+''.join(f'{int(l*U)} {int(h*U)} {b*U//100}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
        wt=[]
        m=(120 if u<=4 else 60) if typ else (20 if u<=4 else 10 if u<=16 else 5)
        for k in range(nn):
            l=u+k*d;h=l+d
            assert all(not(l<a<h) for a,b in bands)
            b=[b for a,b in bands if a<=l][-1]
            x=(p*U/l).__ceil__() if l<W else b*U//100
            data+=f'{int(l*U)} {int(h*U)} {x} {m} {f}\n'
            wt.append(F((surv(l,p)-surv(h,p)+4),U)/(p/h if l<W else F(b,100)))
        vals=list(map(int,check_output(['./certified',str(typ),str(c)],input=data.encode()).split()))
        assert len(vals)==nn and min(wt)>0
        vals=[max(0,x) for x in vals]
        sub=sum(a*b/U for a,b in zip(wt,vals))
        tot+=sub
    return tot

def pol(x):
    assert 0<=x<49
    last=F(1)
    total=last
    for i in range(1,49):
        last=last*x/i
        total+=last
    return total,total+last*x/49/(1-x/50)


def checktails():
    # In the survival calculations expm() is used only for x<=1.90/5; 4 units allow for Taylor and two floors.
    assert F(190,500)**30/factorial(30)<F(1,U)
    # High offer y>=4, Chernoff parameter 4.
    assert 16*(pol(F(1,3))[1]-1)/4 <= 2*(1-1/pol(F(8,3))[0])
    assert 1/(16*pol(F(1))[0]*pol(F(31,3))[0]) < F(1,10**6)
    # Late tail v>=8. Test endpoints of two affine functions.
    b=F('1.87'); d=F('1.90')
    assert max(F(1,6)+F('1.90')/24,(d*d-1)/6)<=F('.435')
    assert F(5,27)<F('.186')
    assert F(5,27)*7+F('.435')**2/2+(2-b)/6 < (8-(d/b-1))*F('.186')
    # Early tail v>=128, including the initial old charge below x.
    t=F('.13'); n=127; extra=F('.015')
    assert F('1.90')/128<extra and (d-b)**2/(2*b)<F('.012')
    a=(F('3.012')+2*extra/b)*t+t*t/(2*(1-t))
    B=t*(3*b-6)+2*b*t*t/(3*(1-2*t/3))+b*t*t/(6*(1-t))
    assert B<-F('.0215')
    z=3*t*n*b/4
    assert z>1 and pol(z)[0]>1000*z
    R=((b+extra)/n+pol(2*t)[1]*b**2/2)/(6*pol(F(1))[0]*t)*F('1.001')/(F('1.5')*t*n*pol(-a-n*B)[0])
    assert R/(b+1-128*B)<F('.001')




p=F('1.6795')
c=2300094
def sensitivity():
    T=F('.12')
    def d(t):
        return F(10,3)-5*p/3+2*p*t/3+2*t/(1-t)+p*p*t*(1-t)/6
    assert d(T)<1 and d(0)>0
    assert F(2658479,10**6)+expm(F('1.72'))>F('2.72')
    slope=(d(T)-d(0))/T
    loss=(1-d(0))*(T-p*T*T/2)-slope*(T*T/2-p*T**3/3)
    q=(1-expm(p))/p-loss
    assert q<F('0.457845')
    return F('0.457845')

def report(a,b):
    t=F(surv(F(32),p)+4,U)*F(186,1870)+F(surv(F(128),p)+4,U)*F(1,1000)+F(1,1000000)
    upper=[-(-z*U//1) for z in (a,b,t)]
    j=F(10,3)-p/3-F(sum(upper),U)
    bound=p+(j-1-p)/(1+sensitivity())
    assert p<bound<F('1.72')
    print('Charge ceilings in 10^-12',*upper)
    print('Lower price at p, units 10^-12',j*U//1)
    print('Floor on the cutoff, units 10^-10',bound*10**10//1)
    return upper,j,bound

if __name__=='__main__':
    checktails()
    check_buckets()
    Path('offsets.txt').write_text('\n'.join(str(max(0,max(v-2500*max(0,x-2*z) for z,v in bench.items())-c)) for x in range(381))+'\n')
    from concurrent.futures import ThreadPoolExecutor
    def calc(i):
        q=one(i,c,160,100,p)
        print('Exact sum', i, q,flush=True)
        return q
    with ThreadPoolExecutor(2) as pool:
        a,b=list(pool.map(calc,[0,1]))
    upper,j,bound=report(a,b)
    assert upper == [12855014186,80494018171,182041268]
    assert j==F(21439751411,8000000000)
    assert bound==F(19591356831,11662760000)
    assert bound>F("1.6798216572")
