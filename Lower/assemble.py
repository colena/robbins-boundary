"""Audit the regenerated band charges, tail and endpoint with rational weights."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
from functools import lru_cache
import os,sys
if not __debug__: raise RuntimeError("Enable assertions")
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,'final')
from early import U,surv,bands
surv=lru_cache(None)(surv)
def charges(filename,ns,column=3):
    rows=iter(Path(filename).read_text().splitlines())
    result=[]
    for index,n in enumerate(ns):
        u=2**index;total=F(0)
        for k in range(n):
            row=list(map(int,next(rows).split()))
            l,h,B=row[:3]
            assert l==F(u*(n+k)*U,n) and h==F(u*(n+k+1)*U,n)
            assert B==[p for t,p in bands if t*U<=l][-1]*U//100
            assert all(not l<t*U<h for t,p in bands)
            assert min(row[3:])>=0 and len(row)==column+1
            if column==7:assert row[7]<=min(row[5],row[6])<=row[3]
            total+=F((surv(F(l,U))-surv(F(h,U))+1)*row[column],B)
        result.append(ceil(total))
    assert next(rows,None) is None
    print(filename,*result,'sum',sum(result))
    return result
def main():
    a=charges('second/earlycells.txt',[200,200,200,128,80,64,40])
    r=charges('second/latecells.txt',[200,200,100,80,64,40,40])
    assert sum(a)==7639408066 and sum(r)==25585708544
    tail=F(surv(F(128))+1,U)*F('.101')+F('0.000001')
    assert tail==F('0.000013600151273')
    assert F(7,3)-F(sum(a)+sum(r),U)-tail>F('2.3000946165')
    a=charges('final/earlycells.txt',[320,320,320,256,128,80,64])
    b=charges('final/driven.txt',[256,256,320,400],7)
    assert sum(a)==7586609344 and sum(b)==24961479102
    assert sum(r[4:])==557067539
    from tail import tail as sharp
    assert sharp<F('0.000012362070014')
    lower=F(7,3)-F(sum(a)+sum(b)+sum(r[4:]),U)-F('0.000012362070014')
    print('New direct lower bound',lower)
    assert lower>F('2.300215815278')>F('2.300113')
    print('Independent calculation, V > 2.300215815278')
if __name__=='__main__':main()
