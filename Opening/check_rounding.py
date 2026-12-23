"""Check the first descent time in Opening/certified.cpp using integers only.

Usage: python3 -B check_rounding.py
Independent of all generated tables and compiled binaries.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

U = 10**12                     # scale in certified.cpp
V = 10**20                     # scale of the independent log lower bound
p = 1_679_500_000_000          # 1.6795 U
c = 2_300_094_000_000          # 2.300094 U
j160 = 2_697_731_000_000       # floor for j(1.60) in price.py


def logd(x, y):
    """Mirror logd(x,y) in certified.cpp, with positive integers x >= y."""
    assert x >= y > 0
    s = 0
    while x >= 2*y:
        s += 693147180559
        y *= 2
    z = (x-y)*U // (x+y)
    q = z*z // U
    k = 1
    while z:
        s += 2*z // k
        z = z*q // U
        k += 2
    return s


def log_lower(a, b):
    """Lower integer bound on V log(1+a/b) from 20 positive terms."""
    assert a > 0 and b > 0
    d = 2*b+a
    power = V*a // d
    total = 0
    for k in range(1, 40, 2):
        # power <= V (a/d)^k
        total += 2*power // k
        power = power*a*a // (d*d)
    return total


def check():
    count = 0
    # For beta=0 the product (1-beta)x is exact. Nonzero beta is
    # confined to h <= 2 and x >= 1.30. Before 5/4 early() returns
    # without calling staticcost(). In [5/4,2] all heights except
    # the initial x=ceil_U(p/l) are hundredths, hence exact products.
    for i in range(100, 400):
        # l=(400+i)/400, h=(401+i)/400, m=20.
        x = (p*400+399+i) // (400+i)
        if x < 13*U//10:
            continue
        assert (200*x+U-1)//U <= 320  # offset at least j160-c
        for t in (5, 10, 15, 19):     # beta = t/20
            a = (20-t)*x             # exact product in units 1/(20 U)
            if a % 20 == 0:
                continue
            # Even before the nonnegative record deduction, d < 0.
            # Thus P=T, and add=x at this first height.
            assert U+x-c-t*(j160-c)//20 < 0
            left = (a+19)//20
            # dist() retains at most indices 0,...,(8+4*(h//1+1))*20.
            jmax = (8+4*((401+i)//400+1))*20
            for j in range(jmax+1):
                T = x+j*(U//20)
                time = logd(T+left, T)*U // x
                # time/U <= log(1+a/(20T))/(x/U)
                assert time*x*V <= log_lower(a, 20*T)*U*U
                count += 1
    assert count == 17976
    print("Verified first descent times for", count, "off-grid cases.")


if __name__ == "__main__":
    check()
