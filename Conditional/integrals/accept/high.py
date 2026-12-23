"""Upper Panjer probabilities. All divisions with an explicit rounding direction."""
from pathlib import Path
S=10**320
U=10**12
M=64
def cu(a,b):return (a+b-1)//b
def logs(j):
    # log(1+1/j) = 2 atanh(1/(2j+1)), lower partial sum
    p=2*j+1
    return 2*sum(S//(k*p**k) for k in range(1,720,2))
ls=[0]+[logs(j) for j in range(1,M)]
assert 3**721>3*S
def make(i,N):
    q=N-i
    # exp(-x)^1024, x=(i/q)*ln(64)/1024
    x=(6*i*ls[1])//(1024*q)
    assert 0<=x<=S
    t=b=S
    for j in range(1,151):
        t=t*x//(S*j)
        b+=t
    a=cu(S*S,b)
    for j in range(10):a=cu(a*a,S)
    pm=[a]
    wt=[j*cu(i*(ls[j]+800),q) for j in range(M)]
    for k in range(1,128):
        pm.append(cu(sum(wt[j]*pm[k-j] for j in range(1,min(M,k+1))),k*S))
    tail=[max(0,(S-sum(pm[:k]))*U//S) for k in range(129)]
    return tail
if __name__=='__main__':
 N=160
 with open('law.txt','w') as f:
    for i in range(N): print(*make(i,N),file=f)
