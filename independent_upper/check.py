"""Check the directed forward calculation and sample inequalities."""
from fractions import Fraction as F
from pathlib import Path
from table import alts, altk, alttail
if not __debug__:
    raise RuntimeError("Assertions required")
def check_identities():
    for n in range(1,32):
        for h in range(1,n+1):
            for i in range(1,n+1):
                # Integrate each possible rejected insertion rank separately.
                old=sum(F(n+2-i-int(k<=i),(n+1)*(n+2)) for k in range(h+1,n+2))
                assert old<=F(n+1-i,n+1)*F(n+2-h,n+2)
        for j in range(17):
            d=F(j,16)
            assert d**2<=d/2+max(0,d-F(1,2))
            if n>=2:assert d**n<=d**2
            assert d<=(1+d*d)/2
    for c in alts:
        n,r=c.numerator,c.denominator
        assert c/(c+1)*(c/(c-1)-1-1/c)==1/(c*c-1)
        assert 1+1/(1+c)<=F(11,8)
        assert alttail(c,c)==c/(c*c-1)
        for i in range(1,201):
            y=F(i,10)
            if y>c:
                a=(1+c)*altk(c,y,False)
                b=(1+c)*altk(c,y)
                assert a**r <= (c/y)**n <= b**r
if __name__=="__main__":
    check_identities()
    rows=Path("cost.log").read_text().splitlines()
    assert len(rows)==30
    for j,row in enumerate(rows[:-1]):
        parts=row.split()
        assert int(parts[0])==j and len(parts)==11
    r=rows[-1].split()
    N,P,m=int(r[0]),int(r[2]),int(r[-1])
    assert m==int(rows[-2].split()[2]) and P==2**59
    assert int(Path('evac.log').read_text().splitlines()[-1].split()[-1])==N
    print('The integer upper price is',N,'/',P,'after',m,'visits.')
    print('Strict decimal upper bound = 2.%012d' % ((N-2*P)*10**12//P+1))
    assert 0 < N < 3*P
    assert (N,m)==(1330461842986425670,306469935), 'Guide decisions changed. Recheck the newly produced price.'
    assert N*10**12 < 2307983392920*P
