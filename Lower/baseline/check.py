"""Independent comparison. Use python3 check.py with assertions enabled."""
from pathlib import Path
from fractions import Fraction as F
from subprocess import check_output, run
from concurrent.futures import ThreadPoolExecutor
import os
from check_singletons import checktails
U=10**12
bands=[(F(i,32),b) for i,b in [(32,165),(36,172),(40,178),(48,182),(64,188),(4096,187)]]
def surv(v):
    p=F(1)
    for (a,b),(h,_) in zip(bands,bands[1:]):
        if a<v:p*=(a/min(h,v))**b
    z=p.numerator*U**100//p.denominator
    l,r=0,U+1
    while l+1<r:
        mid=(l+r)//2
        if mid**100<=z:l=mid
        else:r=mid
    return l

def table(c):
    ps=[(320,2697731),(332,2677724),(344,2658479),(356,2639958),(368,2622119),(380,2604923)]
    for x in range(381):
        lower=max(v-2500*max(0,x-p) for p,v in ps)
        for (a,y),(b,z) in zip(ps,ps[1:]):
            if a<=x<=b:
                lower=max(lower,((x-a)*z+(b-x)*y)//(b-a)-25*(x-a)*(b-x))
        yield str(max(0,lower-c))

def one(job):
    typ=1 if job=='late' else 0
    c=2290000 if job=='base' else 2298000
    path='prices.txt' if job=='strong' else None
    if path:Path(path).write_text('\n'.join(table(c))+'\n')
    tot=0
    charges=[]
    for j,u in enumerate([1,2,4,8,16,32,64]):
        n={'late':[160,160,80,64,40,32,32],'base':[40,40,20,20,10,10,10],
           'strong':[160,160,80,64,32,20,16]}[job][j]
        d=F(u,n)
        assert U*d%1==0
        data='5\n'+''.join(f'{int(l*U)} {int(h*U)} {b*U//100}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
        wt=[]
        m=([75,75,60,30,30,15,15] if typ else [20,20,20,10,10,5,5])[j]
        f={'late':[50,50,40,40,40,40,40],'base':[40]*7,'strong':[200,200,100,100,50,50,50]}[job][j]
        for k in range(n):
            l=u+k*d;h=l+d
            b=[b for a,b in bands if a<=l][-1]
            assert all(not(l<a<h) for a,b1 in bands)
            data+=f'{int(l*U)} {int(h*U)} {b*U//100} {m} {f}\n'
            wt.append(F((surv(l)-surv(h)+1)*100,b*U))
        vals=list(map(int,check_output(['./main',str(typ),str(c)]+([path] if path else []),input=data.encode()).split()))
        assert len(vals)==n and min(vals)>=0
        sub=sum(a*b/U for a,b in zip(wt,vals))
        t=(sub*U).__ceil__()
        charges.append(t);tot+=t
        print(job,u,t,tot,flush=True)
    return F(tot,U)

def main():
    if not __debug__:raise RuntimeError('Use assertions')
    os.chdir(Path(__file__).resolve().parent)
    checktails()
    run(['g++','-std=c++17','-O3','-Wall','-ftrapv','main.cpp','-o','main'],check=True)
    with ThreadPoolExecutor(3) as workers:
        late,base,strong=workers.map(one,['late','base','strong'])
    tail=F(surv(F(128))+1,U)*F('0.101')+F('0.000001')
    assert F('.186')/F('1.87')+F('.001')<F('.101')
    print('upper tail',float(tail))
    L0=F(7,3)-tail-late-base
    L=F(7,3)-tail-late-strong
    print('baseline lower',float(L0),'improved lower',float(L))
    assert L0>F('2.29')
    assert L>F('2.298')
    assert L0>F('2.2956282164') and L>F('2.2982851695')
    return L
if __name__=='__main__':main()
