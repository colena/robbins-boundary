"""Rational checks for a tail at reciprocal time 128 and above."""
from fractions import Fraction as Q
from math import factorial
b=Q(187,100)
t=Q(13,100)
N=32
def exp_upper(x):
    x=Q(x)
    assert x>=0 and x<N+2
    return sum(x**n/factorial(n) for n in range(N+1))+x**(N+1)/factorial(N+1)/(1-x/(N+2))
def exp_lower(x):
    x=Q(x)
    assert x>=0
    return sum(x**n/factorial(n) for n in range(N+1))
def negative(x):
    assert x<=0
    return 1/exp_lower(-x)
# Use (e^{2t}-1)/(2t)-1, and the integrated cumulant of the upper spacings.
lam=127
G=sum(t**n/(n*(2*n-1)) for n in range(1,N+1))+t**(N+1)/(1-t)
F=(b-6)*t+b*((exp_upper(2*t)-1)/(2*t)-1+G)
C=exp_upper(2*t)/(1-t)
M=b*b*((2*t-1)*exp_lower(2*t)+1)/(2*t)**2
# Split at 4b/5. On [4b/5,b] the slope is at least P.
P=exp_lower(Q(8,5)*t)-1
J=1/P+lam*b*Q(4,5)*negative(-P*b*lam/5)
assert lam*P*b/5>1 and F<0
R=C*(b/lam+M)*J*negative(lam*F)/(6*exp_lower(Q(1))*t*lam)
# v>=128, (v-1) >= 127 v/128, (v-128) >= 128 log(v/128).
L=R/(1+b-128*F)
delta=Q(5,27)+(Q(186,100)**3*(1-Q(4,128**2))/108)-((b*b-1)/6)**2/2
H=Q(5,27)/b-delta/(128*(1+b))
print('F,M,P,J,L,delta,H,H+L',list(map(float,[F,M,P,J,L,delta,H,H+L])))
# Compute s(128) rounded up at 1e-18
def surv128():
    segments=((Q(1),174),(Q(9,8),178),(Q(5,4),182),(Q(3,2),184),(Q(2),186),(Q(128),187))
    y=Q(1)
    for (l,degree),(h,_) in zip(segments,segments[1:]):y*=(l/h)**degree
    a,u=0,10**18
    while u-a>1:
        m=(u+a)//2
        if Q(m,10**18)**100>=y:u=m
        else:a=m
    return Q(u,10**18)
S=surv128()
print('Survival',float(S))
tail=(L+H)*S+Q(1,10**12)
partial=Q(7,3)-Q(6052427570+23564256839+539001681-1544262,10**12)
print('Tail',float(tail),'floor',int((partial-tail)*10**15))
# The same early calculation for the initial curves, allowing for one mark and a dip from 1.90 to 1.87.
extra=Q('0.015')
assert Q('1.90')/128<extra and (Q('1.90')-b)**2/(2*b)<Q('0.012')
L0=L*exp_upper(t*(Q('0.012')+2*extra/b))*((b+extra)/lam+M)/(b/lam+M)
assert L0<Q('.001')
# Height 4 and above, exponential tilt 9.
z=Q(3,4)
G0=sum(4*z**j/(factorial(j)*(2*j-1)) for j in range(1,30))+8*z**30/factorial(30)
offset=Q(0)
for i in range(4,40):
    p=Q(i,10)
    f=(1-negative(-3*min(p,2)))/10
    G0-=f
    offset+=f*max(0,Q('1.86')/p-1)
assert all(isinstance(r,Q) for r in [G0, offset, L0, L, H, tail, partial])
assert G0<Q('-.039') and offset<Q('1.337')
assert negative(-Q(9*31,12)-1+offset)/81/Q('1.74')<Q(1,10**12)
assert F<Q('-.02262') and L<Q('.000493') and H<Q('.098599')
assert L+H<Q('.09909159') and tail<Q('0.000012362070014')
assert partial-Q('0.000012362070014')>Q('2.303166829435')
print('Extra mark early constant',float(L0))
print('Tail < 0.000012362070014')
print('Conditional lower > 2.303166829435')
