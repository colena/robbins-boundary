"""Implement the conditional change of coordinates of Lemma 2.1.

This is a demonstration for an individual history, using real coordinates
represented as floats. The proof program integrates the same events exactly
and never relies on floating point evaluation of these quantiles.
"""
from math import comb

def step(old, y, q, alpha=0., c=0.):
    """Return None on acceptance or the new ordered coordinates on rejection.

    old is the sorted sample of virtual coordinates for the bin.
    For a singleton c is the retained lower endpoint. The caller assigns
    the label after an empty-bin rejection and clears it at the next
    rejection in the same bin. q counts whole accepted ranks.
    """
    n=len(old)
    if not (0<y<1 and 0<=c<1 and 0<=alpha<=1 and 0<=q<=n+1):
        raise ValueError("invalid comparison")
    if c and n!=1:raise ValueError("only a singleton may be labelled")
    pts=[c+(1-c)*old[0]] if c else list(old)
    if any(x<=0 or x>=1 for x in pts) or sorted(pts)!=pts:
        raise ValueError("invalid ordered coordinates")
    rank=sum(x<y for x in pts)+1
    if rank<=q or (rank==q+1 and y<=alpha):return None
    z=sorted([y,*pts])
    m=n+1
    def volume(j,s):
        # j! times the weighted simplex volume below s, with z[j:] fixed.
        if c:
            def term(d,e):
                if j==1:return max(s-d,0.) if z[1]>e else 0.
                return max(s-d,0.)**2-max(min(s,e)-d,0.)**2
            if q==0:return term(c,0.)+term(alpha,c)
            return term(c,alpha)
        base=(n-q)*s**j
        if q>=j:return base+s**j*(z[q]>alpha)
        a=min(alpha,s)
        return base+sum(comb(j,i)*a**i*(s-a)**(j-i) for i in range(q+1))
    out=[0.]*m
    u=t=1.
    for j in range(m,0,-1):
        fraction=volume(j,z[j-1])/volume(j,t)
        u*=fraction**(1/j)
        out[j-1]=u
        t=z[j-1]
    return out

if __name__=='__main__':
    assert step([.25],.50,1,c=.50) is None
    assert step([.25],.50,1,c=0.) is not None
    assert step([],.75,0,.50)==[.50]
    from random import Random
    rng=Random(219)
    for n in range(24):
        for _ in range(1500):
            old=sorted(rng.random() for _ in range(n))
            y=rng.random()
            c=rng.randrange(8)/8 if n==1 else 0.
            q=rng.randrange(n+1)
            alpha=rng.randrange(64)/64 if n<3 else 0.
            values=step(old,y,q,alpha,c)
            if values is not None:
                z=sorted([c+(1-c)*p for p in old]+[y])
                assert values==sorted(values)
                assert all(0<=a<=b+2e-13 for a,b in zip(values,z))
    print("Examples and coordinate order checks passed.")

