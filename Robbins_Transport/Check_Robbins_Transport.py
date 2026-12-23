"""Exact arithmetic for the short proofs in the main paper. Python 3, no packages.
The sensitivity test uses V >= 23/10. Run the full replay for this premise and
the row enclosures. These tests alone do not regenerate all the rows.
"""
from fractions import Fraction as Q
from math import ceil, factorial
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

@lru_cache(None)
def ex(x):
    """Lower and upper bounds for exp(-x) by Taylor's theorem."""
    x=Q(x)
    assert 0 <= x <= 3
    s=term=Q(1)
    for i in range(1,16):
        term *= -x/i
        s += term
    return s,s-term*x/16
def lo(x):return ex(x)[0]
def hi(x):return ex(x)[1]
def floor12(x):return x*10**12//1

def sensitivity():
    V,P,m=Q('2.30'),Q('1.6916'),Q(9,4)
    assert hi(4*P/9)<Q(1,2) and lo(Q(3,2))>Q(1,5)
    extra=(m-P)*Q(9,8)/m**2*(lo(Q(9,8))**2+2*lo(Q(3,4))-3*hi(Q(5,4)))
    assert extra>Q('.02365')
    margin=V+2*lo(P)+extra-1-P
    assert margin>Q('.00050')
    print('First opportunity and mandatory acceptance slack, floors /1e12', floor12(extra),floor12(margin))
    T=Q('.27')
    s=1-T
    a=s*P
    price=(1+P)/2+hi(P*T)*(Q(7,3)-(1+a)/2+T/s*(2-a+a*a/6)+1-a/3)
    assert price<Q('2.7274')
    m=Q('1.4')
    assert V+2*lo(1)>3 and (1-lo(m))/m<Q('.54')
    print('One-switch price ceiling /1e12',ceil(price*10**12))
    cuts=[(Q(1),Q(3)),(m,(10-m)/3),(m,Q('2.7274')+Q('.54')*(P-m)),(P,Q('2.7274'))]
    # Trapezoidal sum, followed by the original left sum as a cross-check.
    for trapezoid,N in [(True,12),(False,256)]:
        dz=(P-1)/N
        for beta,target in zip(map(Q,['0','.22','.239']),map(Q,['.22','.239','.2404' if trapezoid else '.24'])):
            tests=[]
            for x,u in cuts:
                val=1+V-u
                for i in range(N+int(trapezoid)):
                    z=i*dz
                    g=max(0,hi(z)*max(0,2+x-u-(1+beta)*z)-lo(P))
                    loss=max((1-z/P)*g,g-z/P*lo(P))
                    val-=dz*loss/(2 if trapezoid and i in (0,N) else 1)
                assert val>x*target
                tests.append(floor12(val/x))
            print(N,beta,'four slope floors /1e12',*tests)
sensitivity()
def exp_minus(y):
    # Partial sum for exp(y) is a positive denominator lower bound.
    return 1/sum(y**j/factorial(j) for j in range(60))
def one_minus_cos(y):
    # For y<=2 the t-dependent lower polynomial divided by y^2 is
    # decreasing (its derivative in y^2 is bounded by -1/24 + 8/720).
    return y*y/2-y**4/24+y**6/720-y**8/40320
# pi = 4(atan(1/2)+atan(1/3)) by addition; alternating lower truncations.
pi_lo=4*sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(10) for k in (2,3))
assert pi_lo>Q('3.14')
B=Q('1.86')
D=Q('2.50')
lam=Q(15)
L=Q(28,27)-B+B**2/3
H=Q(28,27)+D-4+8/(3*D)
assert L<=Q('.34') and H<=Q('.604')
assert L-B**3/(54*lam)>Q('.32') and 3*B/3<=2
assert one_minus_cos(Q(2))>4*Q('.35') and Q('.32')*Q('.35')>Q('.10')
assert 8*B/3<=2*pi_lo-1 and one_minus_cos(Q(1))>Q('.45')
def tail2(y):
    return y**3*(Q(1,3)-y*y/84)**2
a=Q('.37')
assert 3*4/(3*D*D)>=Q('.64')
assert 8*4/(3*D*D)>=Q('1.70')
assert tail2(Q('.64'))>(Q('.50')-(B-1)*(lam-1)/lam*Q('.45'))**2
assert tail2(Q('1.70'))>3*a*a
# Integrate t exp(-a lambda sqrt(t)) with t=u^2. Integrating
# from 2.82 instead of sqrt(8) can only enlarge the upper bound.
h=Q('2.82')
assert h*h<8
r=1/(a*lam)
extra=2/a*(h**3+3*h*h*r+6*h*r*r+6*r**3)*exp_minus(h/r)
middle=lam*Q(55,2)*exp_minus(lam/2)
assert (5+middle+extra)<Q('1.66417851')*pi_lo<Q('1.70')*pi_lo
print('High-frequency term ceiling, in units of 1e-12:',-(-extra*10**12//1))
print('Full integral ceiling, in units of 1e-8:',-(-(5+middle+extra)*10**8//1))
print('Density derivative coefficient ceiling, in units of 1e-8:',-(-(5+middle+extra)*10**8//pi_lo))
v=lam+1
c=Q(1,2)-1/(6*v)
dist=Q(1,4)-c/4+1/(6*v)
# For the atom use the exact mean absolute distance. The
# crossing conversion requires (v/lambda)*distance <= .16.
cstar=Q(1,2)
d=cstar-4/(3*D*D)
assert 1-B/3<c and d<c
atom=d+(cstar-d)**4/(4*cstar**3)
assert atom<=Q('.291')
assert dist+Q('.291')/lam < Q('.15742084') < Q('.16')
print('Scaled distance ceiling, in units of 1e-8:',-(-(dist+Q('.291')/lam)*10**8//1))
# Mean bounds are monotone after subtracting the linear term.
assert Q(4,3)+c-2+(Q('1.74')**2+(v-2)*B*B)/(6*v)>=Q('.34')
assert Q(4,3)+Q(1,2)-2+B*B/6<=Q('.44')
low=(Q('.14')*v+Q('.34'))**2
high=(Q('.5')*v-Q('.44'))**2
assert low/(low+Q('.34')*lam)-Q('.604')*lam/(high+Q('.604')*lam)>Q('.64')*Q('.16')*Q('1.70')
print('Dense crossing inequalities passed.')

def settlement():
    D=10**12
    a=sum([3144991783,2113956789,589901428,132121875,35626396,6323414,636792])
    r=sum([11175781685,7490726485,3637187811,1260560858])-1544262
    c=539926589-2549164
    assert (a,r,c)==(6023558477,23562712577,537377425)
    low=Q(7,3)-Q(a+r+c,D)-Q(12206284324979,10**18)
    numerator=1330461842986425670-sum([16577657837063,2298042418342,2219310062190,
        2347665192778,11961766834851,136166999684,3900822305932,446100605584])
    assert numerator==1330421955454169246
    high=Q(numerator,2**59)-Q(31546166+456147+98731+15419,D)
    assert low==Q(6909592435710025063,3000000000000000000)
    assert high==Q(162402763863982780875826943,70368744177664000000000000)
    assert Q('2.303197478570')<low<high<Q('2.307882082619')
    print("Lower endpoint",low)
    print("Upper endpoint",high)
    print('Exact recombination passed. Run the full replay for the underlying prices.')
settlement()
