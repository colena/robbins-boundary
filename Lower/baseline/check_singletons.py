"""Check six singleton price comparisons given V>=2.29562. No imported numerical tables."""
from fractions import Fraction as F
from subprocess import check_output,run
from pathlib import Path
from math import factorial
import os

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
def one(typ,c,n,f,p):
    tot=F(0)
    for u in (1,2,4,8,16,32,64):
        if typ and u>=8:break
        nn=max(n//(2 if u>=4 else 1)//(2 if u>=16 else 1),8)
        d=F(u,nn)
        assert U*d % 1==0
        data=str(int(p*U))+' 7\n'+''.join(f'{int(l*U)} {int(h*U)} {b*U//100}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
        wt=[]
        m=(20 if u<=4 else 10 if u<=16 else 5)*(3 if typ else 1)
        for k in range(nn):
            l=u+k*d;h=l+d
            b=[b for a,b in bands if a<=l][-1]
            x=(p*U/l).__ceil__() if l<W else b*U//100
            data+=f'{int(l*U)} {int(h*U)} {x} {m} {f}\n'
            wt.append(F((surv(l,p)-surv(h,p)+4),U)/(p/h if l<W else F(b,100)))
        vals=list(map(int,check_output(['./singleton',str(typ),str(c)],input=data.encode()).split()))
        assert len(vals)==nn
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
    # expm() used only for x<=1.90/5; 4 units allow for Taylor and two floors.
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


def verify():
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    os.chdir(Path(__file__).resolve().parent)
    run(['g++','-std=c++17','-O3','-Wall','-ftrapv','singleton.cpp','-o','singleton'],check=True)
    checktails()
    data={160:2697731,166:2677724,172:2658479,178:2639958,184:2622119,190:2604923}
    from concurrent.futures import ThreadPoolExecutor
    def compute(it):
        idx,target=it
        p=F(idx,100)
        a=one(0,2295620,64,50,p)
        b=one(1,2295620,64,25,p)
        late=F(surv(F(8),p)+4,U)*F(186,1870)
        early=F(surv(F(128),p)+4,U)*F(1,1000)
        high=F(1,1000000)
        L=F(10,3)-p/3-a-b-late-early-high
        print(idx,'early',float(a),'late',float(b),'tails',float(late+early+high),'lower',float(L),flush=True)
        assert L>F(target,10**6)
        return idx,int(L*10**6)
    with ThreadPoolExecutor(3) as pool:
        print(list(pool.map(compute,data.items())))
    print("Singleton lower bounds verified assuming V >= 2.29562.")
    return data


if __name__=='__main__':verify()
