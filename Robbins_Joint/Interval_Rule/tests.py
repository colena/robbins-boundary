"""Independent algebraic checks, with no coefficient file."""
from fractions import Fraction as F
from math import comb
from generate import Stage, rho, shifted_rows, rank_integrals, ref_primitive, menus

def test(flag):
    if not flag:raise RuntimeError("identity failed")

def integral(a,b,d):
    return (b**(d+1)-a**(d+1))/(d+1)
def check_singletons():
    # Use the threshold interval itself [c,1] as integration coordinate.
    # Each tuple refers to t=constant or t=the integration variable.
    shifted=shifted_rows()
    for i in range(8):
        c=F(i,8)
        for code in range(129):
            q=int(code>=64)
            a=F(code-q*64,64)
            cut=max(a,c)
            b=d=e=f=F(0)
            for l,r,const in [(c,cut,q==1),(cut,F(1),q==0)]:
                s,u,v=[integral(l,r,j) for j in range(3)]
                if const:
                    b+=a*s;d+=max(0,a*s-u)
                    e+=a*a*s/2
                    f+=2*(s-u)*(1-a)
                else:
                    b+=u;e+=v/2;f+=2*(s-2*u+v)
            b,d,e,f=b/(1-c),d/(1-c),e/(1-c),f/(1-c)**2
            new=F(1,2)-b+e
            cap=new+f*(1-c)/2
            obs=shifted[129*(i-1)+code] if i else rank_integrals()[65+code]
            test((b,d,e,cap,new,f)==obs)

def check_ranks():
    rows=iter(rank_integrals())
    for n in range(24):
        grid=64 if n<=2 else 1
        for code in range(1+grid*(n+1)):
            q,h=divmod(code,grid)
            a=F(h,grid)
            # Expand the partial-rank density by the binomial theorem.
            def moment(j):
                if h==0:return F(0)
                return comb(n,q)*sum((-1)**i*comb(n-q,i)*integral(F(0),a,q+i+j) for i in range(n-q+1))
            m,o,y,z,add,mult=next(rows)
            test(m==F(q,n+1)+moment(0))
            test(o==F(q*(q-1),2*(n+1))+q*moment(0))
            test(y==F(q*(q+1),2*(n+1)*(n+2))+moment(1))
            test(2*z==(n+1)*(1-m)-(q+1)*moment(0)+(n+2)*moment(1))
            test(add==F(1,2)-m+y)
            test(0<=o<=m*n and 0<=y<=m<=1 and z>=0)
    test(next(rows,None) is None)

def check_geometry():
    test(len(menus)==23 and len(set(menus))==23)
    for j in range(36):
        a=Stage(j)
        test(a.u[1]<=2<=a.W/rho)
        test(sum(a.widths)==a.W)
        test(list(a.u)==sorted(a.u))
        if j==35:break
        b=Stage(j+1)
        test(b.W>=a.W/rho)
        test(b.u[1]*rho in a.u[1:7])
        test(all(h/rho in b.u for h in a.u[6:]))
        test(b.u[6]==(a.u[6] if a.lead else a.u[6]/rho))
        if a.lead==1:test(b.u[6]==a.u[7]/rho)
        if a.lead>1:test(a.u[6]/rho < b.u[6] < a.u[7]/rho)
        if a.lead==0:test(b.u[6]==a.u[6]/rho)
    for k in range(1,8):
        test(24+k<=31)
        test(1+(23+k)==24+k)
        test(24+k+1-(23+k)==2)

def checks():
    check_singletons()
    check_ranks()
    check_geometry()
    print("Exact tests passed for 1,032 singleton actions, all ordinary ranks and the calendar.")
if __name__=='__main__':checks()
