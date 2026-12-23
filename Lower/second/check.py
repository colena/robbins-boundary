"""New lower comparison. Requires six singleton checks from the preceding comparison.
Run python3 check.py with assertions enabled. Outputs use units 10^-12.
"""
from pathlib import Path
from fractions import Fraction as F
from subprocess import check_output, run
from concurrent.futures import ThreadPoolExecutor
import os
from math import factorial
U=10**12
bands=[(F(i,32),b) for i,b in [(32,174),(36,178),(40,182),(48,184),(64,186),(4096,187)]]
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
    c=2300000
    path='prices.txt' if not typ else None
    
    of=open(job+'cells.txt','w')
    tot=0
    charges=[]
    for j,u in enumerate([1,2,4,8,16,32,64]):
        if not typ and j%3!=int(job):continue
        n={'late':[200,200,100,80,64,40,40],
           'strong':[200,200,200,128,80,64,40]}['late' if typ else 'strong'][j]
        d=F(u,n)
        assert U*d%1==0
        data='5\n'+''.join(f'{int(l*U)} {int(h*U)} {b*U//100}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
        wt=[]
        m=([75,75,60,30,30,15,15] if typ else [20,20,20,10,10,5,5])[j]
        f={'late':[50,50,40,40,40,40,40],'strong':[100,100,50,50,50,50,50]}['late' if typ else 'strong'][j]
        for k in range(n):
            l=u+k*d;h=l+d
            b=[b for a,b in bands if a<=l][-1]
            assert all(not(l<a<h) for a,b1 in bands)
            data+=f'{int(l*U)} {int(h*U)} {b*U//100} {m} {f}\n'
            wt.append(F((surv(l)-surv(h)+1)*100,b*U))
        vals=list(map(int,check_output(['./main',str(typ),str(c)]+([path] if path else []),input=data.encode()).split()))
        assert len(vals)==n and min(vals)>=0
        for k,val in enumerate(vals):
            l=u+k*d;h=l+d;B=[b for a,b in bands if a<=l][-1]
            print(int(l*U),int(h*U),B*U//100,val,file=of)
        of.flush()
        sub=sum(a*b/U for a,b in zip(wt,vals))
        t=(sub*U).__ceil__()
        charges.append(t);tot+=t
        print('late' if typ else 'early',u,t,flush=True)
    of.close()
    return F(tot,U)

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
    src=Path('main.cpp').read_text()
    assert all(','.join(map(str,z)) in src for z in [weights,means])
    return True

def main():
    if not __debug__:raise RuntimeError('Use assertions')
    os.chdir(Path(__file__).resolve().parent)
    check_buckets()
    run(['g++','-std=c++17','-O3','-Wall','-ftrapv','main.cpp','-o','main'],check=True)
    Path('prices.txt').write_text('\n'.join(table(2300000))+'\n')
    with ThreadPoolExecutor(3) as workers:
        late,a,b,c=workers.map(one,['late','0','1','2'])
        strong=a+b+c
    lines=[s for j in range(3) for s in Path(str(j)+'cells.txt').read_text().splitlines()]
    Path('earlycells.txt').write_text('\n'.join(sorted(lines,key=lambda s:int(s.split()[0])))+'\n')
    for j in range(3):Path(str(j)+'cells.txt').unlink()
    tail=F(surv(F(128))+1,U)*F('0.101')+F('0.000001')
    assert F('.186')/F('1.87')+F('.001')<F('.101')
    assert tail==F('0.000013600151273')
    assert late*U==25585708544 and strong*U==7639408066
    print('late and early units',late*U,strong*U)
    print('upper tail',float(tail))
    L=F(7,3)-tail-late-strong
    print('improved lower',float(L))
    assert L>F('2.3000946165')>F('2.300')
    return L
if __name__=='__main__':main()
