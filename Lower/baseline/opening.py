"""Check the first acceptance threshold by testing a single inserted mark."""
from check_singletons import *
from sys import argv
assert __debug__
checktails()
p=F(argv[1]); n=int(argv[2])
assert F('1.60')<=p<=F('1.90') and p*U%1==0 and n in (64,128,256)
a=one(0,2300094,n,100,p)
b=one(1,2300094,n,50,p)
high=F(1,10**6)
late=F(surv(F(8),p)+4,U)*F(186,1870)
early=F(surv(F(128),p)+4,U)*F(1,1000)
L=F(10,3)-p/3-a-b-late-early-high
print(p,n,'early',float(a),'late',float(b),'tails',float(late+early+high),'lower',float(L),'margin',float(L-1-p),flush=True)
assert p==F('1.675') and n==128
assert a<F('.015615604742') and b<F('.081416058535') and late+early+high<F('.002523270006')
assert L>F('2.6754450667')
h=F('.1')
def H(t):
    r=F(1)-t
    return (10-5*r*p)/3+t/r*(2-r*p+r*r*p*p/6)
assert H(h)<1
a0=1-H(0)
s=(H(h)-H(0))/h
upper=(1-sum((-p)**i/factorial(i) for i in range(24)))/p
q=upper-(h*a0-h*h*(p*a0+s)/2+h**3*p*s/3)
assert q<F('.460') and F('1.46')*F('.0003048')<F('.0004450667')
print('Opening threshold > 1.6753048')
