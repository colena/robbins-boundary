"""Rational reassembly of the four conditional numerical inputs."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from pathlib import Path
from dense.energy import U, bands, surv

if not __debug__:
    raise RuntimeError('Keep assertions enabled')
root = Path(__file__).resolve().parent
surv = lru_cache(None)(surv)

def read(file, n=None):
    a = [list(map(int, row.split())) for row in (root/file).read_text().splitlines()]
    assert n is None or len(a) == n, file
    return a

def grid(sizes, first=1):
    for k,n in enumerate(sizes):
        step = F(first*2**k*U,n)
        assert step.denominator == 1
        for i in range(n):
            a = int(step)*(n+i)
            b = [int(b*U) for t,b in bands if t*U <= a][-1]
            assert not any(a < t*U < a+step for t,_ in bands)
            yield [a,a+int(step),b]

def weight(key, sign=1):
    a,b,w = key
    q = F(surv(F(a,U))-surv(F(b,U))+sign,w)
    assert q>0
    return q

def acceptance():
    base = read('accept/base.txt',1488)
    for name,j,n in [('savings',0,75),('gains',10,65),('optional',10,65),('grouped',60,15)]:
        for i,r in enumerate(read('accept/'+name+'.txt',n),j):
            assert base[i][:3]==r[:3] and min(r[3:])>=0
            base[i][-1] -= r[-1]+(r[5] if name=='grouped' else 0)
    for name in ['early','last3','last4','last5','last8']:
        j = 0 if name=='early' else 1344
        for i,r in enumerate(read('accept/'+name+'.txt',1344 if not j else 144),j):
            assert base[i][:3]==r[:3] and len(r)>=4
            base[i][-1] = min(base[i][-1],r[-1])
    sub = read('accept/time.txt',2784)
    for p,q in zip(sub,read('accept/rows.txt',2272)):
        assert p[:3]==q[:3] and len(q)==4
        p[3] = min(p[3],q[3])
    sizes = [320,320,320,256,128,80,64]
    totals = [F(0)]*7
    j = 0
    for i,key in enumerate(grid(sizes)):
        a,b,w = key
        assert base[i][:3]==key and base[i][-1]>=0
        v = weight(key)*base[i][-1]
        if i<1216:
            n = 1 if i<96 else 4 if i<320 else 2
            z = F(0)
            for k in range(n):
                r = sub[j]
                j += 1
                assert r[:3]==[a+(b-a)*k//n,a+(b-a)*(k+1)//n,w] and r[3]>=0
                z += weight(r[:3])*r[3]
            v = min(v,z)
        totals[(a//U).bit_length()-1] += v
    assert j==len(sub)
    return sum(map(ceil,totals))

def rejection():
    a,b,c,d,e,f,g = [read('reject/'+s+'.txt',1232) for s in
        ('basic','refined','tree','credits','six','wide','sharper')]
    gain = read('arrival/rows.txt',512)
    x = F(0)
    totals = [F(0)]*4
    for i,key in enumerate(grid([256,256,320,400])):
        assert all(v[i][:3]==key for v in (a,b,c,d,e,f,g))
        raw = min(v[i][-1] for v in (a,b,c))
        credit = max(v[i][3] for v in (d,e,f))
        assert raw>=credit>=0 and g[i][3]>=g[i][4]>=g[i][5]>=0
        totals[(key[0]//U).bit_length()-1] += weight(key)*(raw-credit+g[i][5])
        if i<len(gain):
            r = gain[i]
            assert r[:3]==key and len(r)==5 and min(r[3:])>=0
            x += weight(key,-1)*sum(r[3:])
    return sum(map(ceil,totals)),int(x)

def dense():
    raw = 0
    reduction = F(0)
    prices = read('dense/energy.txt')[-144:]
    assert len(prices)==144
    for key,r,s in zip(grid([64,40,40],16),prices,read('dense/dense.txt',144)):
        a,b,c,e,keep = r
        assert [a,b]==key[:2] and keep==1 and c>=e>=0
        assert s[:3]==[a,b,e] and s[3]>=0
        delta = weight(key,-1)*s[3]
        assert int(delta)==s[4] and delta<=e
        raw += e
        reduction += delta
    return raw-int(reduction)

if __name__=='__main__':
    a = acceptance()
    b,d = rejection()
    c = dense()
    assert (a,b,c,d)==(6052427570,23564256839,539001681,1544262)
    print('Acceptance, rejection, dense histories and first-arrival credit (10^-12)')
    print(a,b,c,d)
    # The analytic remainder is a separate premise.
    result = F(7,3)-F(a+b+c-d,U)-F('.000012362070014')
    assert result>F('2.303166829435')
    print('With remainder 0.000012362070014, conditional lower endpoint =', result)
