"""Assembly checks for Robbins_Boundary.tex. Does not rerun the pricing sweeps."""
import ast
import re
import os
import sys
import subprocess
from pathlib import Path
from fractions import Fraction as F
from math import factorial
if not __debug__:raise RuntimeError("Keep assertions enabled")
root=Path(__file__).resolve().parent
os.chdir(root)
def run(folder,*args):
    subprocess.run([sys.executable,'-B',*args],cwd=folder,check=True)
def literal(path,key):
    for row in ast.parse(Path(path).read_text()).body:
        if isinstance(row,ast.Assign) and getattr(row.targets[0],'id',None)==key:
            return ast.literal_eval(row.value)
    raise KeyError(key)
U=10**12
run('Lower','assemble.py')
run('Opening','check_rounding.py')
run('FirstCutoff','check_first.py')
# Confirm the singleton dependencies for the stronger lower cutoff and forward correction.
bench=literal('Opening/price.py','bench')
assert bench==dict(literal('independent_upper/claims.py','pts'))
assert repr(list(bench.items())) in Path('Lower/record/single.log').read_text()
sys.path.insert(0,str(root/'Opening'))
import price
price.checktails()
os.chdir(root/"Opening")
price.check_buckets()
os.chdir(root)
opening=Path('Opening/reproduced.log').read_text()
a,b=[F(re.search(r'Exact sum '+str(i)+r' (\d+/\d+)',opening)[1]) for i in range(2)]
charges,j,lower_b=price.report(a,b)
assert charges==[12855014186,80494018171,182041268]
assert j==F('2.679968926375')
assert lower_b==F(19591356831,11662760000)
bl,bu=F('1.6798216572'),F('1.6914252')
assert lower_b>bl and (bl+bu)/2==F('1.6856234286')
assert (bu-bl)/2==F('.0058017714') and 1-(bu-bl)/F('.015')>F('.2264')
vp=F(7,3)-F(7586609344+24961479102+557067539,U)-F('0.000012362070014')
assert vp>F('2.300215815278')>F('2.300094')
fdir=Path('independent_upper/reproduced')
cost=(fdir/'cost.log').read_text().strip().splitlines()[-1].split()
assert cost[-1]=='306469935' and int(cost[2])==2**59 and int(cost[0])==1330461842986425670
credit=(fdir/'claims.log').read_text().strip().splitlines()[-1].split()
assert int(credit[1])==10222460 and int(credit[3])==2307973170460
vu=F(int(cost[0]),int(cost[2]))-F(int(credit[1]),U)
assert vu<F('2.307973170460')
# Exact rational arithmetic in the conditional statements.
assert 11175781685+7490726485+3637187811+1260560858==23564256839
assert 539926589-924908==539001681 and 1174546+369716==1544262
assert 6052427570+23564256839+539001681-1544262==30154141828
vl=F(7,3)-F(30154141828,U)-F('0.000012362070014')
oldl=F(10129146473462,2**42)
oldu=F(5989735342553334450123580560187728,2**111)
assert vl>F('2.303166829435')>oldl
assert oldu-F('0.000006357808')<F('2.307155773228')<oldu
assert (F('2.307155773228')+F('2.303166829435'))/2==F('2.3051613013315')
assert (F('2.307155773228')-F('2.303166829435'))/2==F('.0019944718965')
assert 1-(F('2.307155773228')-F('2.303166829435'))/(oldu-oldl)>F('.01769')
# Check the example for the exact policy iteration estimate by directed rational bounds.
# Estimate Q=(11^5 exp(5*9*a0/128))^(1/6) exp(-699/20).
def expbounds(x,n=180):
    assert 0<=x<n+2
    s=sum(x**i/factorial(i) for i in range(n+1))
    return s,s+x**(n+1)/factorial(n+1)/(1-x/(n+2))
x=F(699*6,20)-F(5*124,128)
def root6(q):
    scale=10**38
    l,r=0,scale
    while r>l+1:
        mid=(l+r)//2
        if (mid**6)*q.denominator<=scale**6*q.numerator:l=mid
        else:r=mid
    return F(l,scale),F(r,scale)
# For the large exponent use the fourth power after range reduction.
xl,xh=expbounds(x/4)
lo=root6(11**5/xh**4)[0]
hi=root6(11**5/xl**4)[1]
lg=F('33.0')
while expbounds(lg)[0]<F(7,3)/lo:lg+=F(1,10000)
assert (15*49*(F(4,3)+lg))**4 * hi**3 < F('0.000000855')**4
print("Checked boundary, rank and series arithmetic.")
print("The conditional calculation assumes the four integral hypotheses and the stated policy hypotheses.")
