from pathlib import Path
from fractions import Fraction as F
from subprocess import check_output
from math import ceil
import sys
U=10**12
bands=[(F(i,32),F(b,100)) for i,b in [(32,174),(36,178),(40,182),(48,184),(64,186),(4096,187)]]
def surv(v):
    p=F(1)
    for (a,b),(h,_) in zip(bands,bands[1:]):
        if a<v:p*=(a/min(h,v))**int(100*b)
    z=p.numerator*U**100//p.denominator
    l,r=0,U+1
    while l+1<r:
        mid=(l+r)//2
        if mid**100<=z:l=mid
        else:r=mid
    return l
def D(v,j=1):
    return sum(b**(j+1)*(min(v,h)**j-a**j) for (a,b),(h,_) in zip(bands,bands[1:]) if a<v)/(j*(j+1)*v**j)
def e(v,B):
    return F(4,3)+F(1,2)-1/(6*v)-B+(v-1)*(2-B)+D(v)/3
def weight(l,h,B):
    return F(surv(l)-surv(h)+1,U)/B
def read(path):
    last=F(1)
    for row in Path(path).read_text().splitlines():
        l,h,B,cost=(F(int(t),U) for t in row.split())
        assert last==l and h>l and cost>=0
        assert any(a<=l<h<=z and b==B for (a,b),(z,_) in zip(bands,bands[1:]))
        last=h
        yield l,h,B,cost
    assert last==128
def gap(p):
    if p<16:return F(0)
    lam=p-1
    c=F(1,2)-1/(6*p)
    left=(F('.14')*p+F('.34'))**2
    right=(p/2-F('.44'))**2
    delta=left/(left+F('.34')*lam)-F('.604')*lam/(right+F('.604')*lam)
    return lam/p*c**3/3*(delta-F('.64')*F('.16')*F('1.70'))
def run(m=200,mult=4):
    a=list(read('latecells.txt'))
    data='5\n'+''.join(f'{int(l*U)} {int(h*U)} {int(b*U)}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
    groups={}
    for l,h,B,old in a:
        if l<4:continue
        n=mult if l<=32 else min(mult,4)
        for j in range(n):
            p=l+(h-l)*j/n
            q=l+(h-l)*(j+1)/n
            assert (p*U)%1==0
            k=min(m,150) if l>=32 else m
            data+=f'{int(p*U)} {int(B*U)} {k} {ceil(U*e((p+q)/2,B))}\n'
            groups.setdefault(l,[]).append((p,q,B))
    raw=check_output(['./energy'],input=data.encode())
    vals=iter(map(int,raw.split()))
    def energy(p,q,B):
        Y=F(next(vals),U)
        # E Z(2)^2 / (2v), minus weighted lower bound for E Z(B)_-^2 / (2v)
        m2=max(e(p,F(2))**2,e(q,F(2))**2)
        z=m2-D(p,2)/9
        top=F(5,27)*(1-1/q)+max(z/(2*p),z/(2*q))
        return (top-Y/(2*q)-gap(p)/q)*weight(p,q,B)
    before=after=F(0)
    log=open('energy.txt','w')
    for k in range(7):
        x=y=0
        count=n=0
        for l,h,B,old in a:
            if not 2**k<=l<2**(k+1):continue
            c=weight(l,h,B)*old
            z=sum(energy(*t) for t in groups[l]) if l>=4 else c
            assert z>=0
            if z<c:count+=1
            n+=1;x+=c;y+=min(c,z)
            print(int(l*U),int(h*U),ceil(c*U),ceil(z*U),int(z<c),file=log)
        print("band",2**k,count,"of",n,"saved",float(x-y),flush=True)
        before+=F(ceil(x*U),U);after+=F(ceil(y*U),U)
    assert next(vals,None)==None
    assert before==F(25585708544,U)
    log.close()
    print('late original',int(before*U),'new',int(after*U))
    early=sum(c*weight(l,h,B) for l,h,B,c in read('earlycells.txt'))
    assert early <= F(7639408066,U)
    early=F(7639408066,U)
    # tail rule is 1.87, dominating all earlier thresholds
    assert (F(5,27)/F('1.87')+F('.001'))<F('.100031')
    tail=F(surv(F(128))+1,U)*F('.100031')+F('0.000001')
    L=F(7,3)-early-after-tail
    print('early',int(early*U),'tail',float(tail),'lower',float(L),'rounded',L.numerator*10**12//L.denominator)
    if m==200 and mult==4:
        assert after==F(25566682377,U)
        assert tail==F("0.000013479264673163") and L>F("2.300113763625")
    return L
if __name__=='__main__':run()
