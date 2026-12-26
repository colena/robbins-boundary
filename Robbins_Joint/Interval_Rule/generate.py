#!/usr/bin/env python3
"""Coefficients for the residual and interval rule. No inputs are read.

Includes a reimplementation of common forward-pricing techniques from
sinana, Robbins' problem, v1.2, doi:10.5281/zenodo.25266731 (CC BY 4.0).
See the note for attribution, changes and the independent policy design.
"""
from fractions import Fraction as Rat
from functools import cache
from math import ceil, comb, isqrt
from bisect import bisect_right

# Grids for probability/price, policy guides and exit mixtures.
Q, A, B = 2**52, 2**24, 2**72
rho = Rat(57,50)
first_edge = Rat(149,100)
block = (1 - 1 / rho) / 10
windows = (3,6,9,13,17,21,25,28,30,32,34,36)
# Fixed candidate deterministic continuations. The first part moves
# from z to w. The next four thresholds revert towards 2.
def schedule(z,w):
    return tuple(round(Rat((3-i)*z+i*w,3)) for i in range(4))+tuple(
        round(Rat((4-i)*w+i*196,4)) for i in range(1,5))
menus=tuple(schedule(z,w) for z,targets in (
    (157,(174,201)),(171,(171,190,215)),(185,(173,192,214)),
    (198,(174,193,214)),(211,(177,196,219)),(224,(178,200,226)),
    (239,(186,211,235)),(255,(191,220)),(277,(209,))) for w in targets)
assert len(menus)==23

def require(test):
    if not test:
        raise ArithmeticError("coefficient invariant failed")


def emit(*ints):
    if any(type(i) is not int or i < 0 for i in ints):
        raise ValueError("invalid policy word")
    print(*ints)


def write_upper(*values):
    emit(*(ceil(Q * x) for x in values))


@cache
def survival(x):
    """Contain exp(-x) by evaluating exp(x/m) for integral m a power of 2."""
    require(x >= 0)
    m = 1
    while m < x:
        m *= 2
    u = x / m
    term = partial = Rat(1)
    for j in range(1, 101):
        term *= u / j
        partial += term
    # Ratios after the first omitted term are at most 1/102.
    error = term * u * 102 / (101 * 101)
    D = 2**448
    lower = D // (partial + error)
    upper = ceil(D / partial)
    while m > 1:
        lower = lower**2 // D
        upper = -((-upper**2) // D)
        m //= 2
    require(0 <= lower <= upper <= D)
    return Rat(lower, D), Rat(upper, D)


@cache
def counts(mu, size):
    """Mass and tail interval vectors for the visible and expansion counts."""
    vmin, vmax = survival(mu)
    y = Rat(1)
    acc = Rat(0)
    pm, tail = [], []
    for j in range(size):
        pm.append((y * vmin, min(Rat(1), y * vmax)))
        tail.append((max(Rat(0), 1 - acc * vmax), 1 - acc * vmin))
        acc += y
        y *= mu / (j + 1)
    # Check the width of the enclosure at the probability grid.
    for lower, upper in pm + tail:
        require(0 <= lower <= upper <= 1)
        require(ceil(Q * upper) - 2 <= Q * lower)
    return pm, tail


class Stage:
    def __init__(self, j):
        self.j, self.v = j, rho**j
        low = bisect_right((12, 22), j)
        retired = int(j >= 18)
        tick = j - retired
        size = 4 - bisect_right((6, 9, 17), tick)
        first = bisect_right(windows, tick)
        boundary = windows[first:first+size]
        # A high edge with calendar index e has constant physical height L*rho^(5+e).
        self.u = (Rat(0), *(first_edge * rho**max(low, k-retired) for k in range(6)),
                  *(first_edge * rho**(5+e-j) for e in boundary))
        self.W, self.last = self.u[-1], 5 + size
        self.lead = 0 if j == 17 else boundary[0] - tick
        self.widths = tuple(b-a for a,b in zip(self.u, self.u[1:])) + (Rat(0),) * (4-size)
        require(len(self.widths) == 10 and 0 < self.u[1] <= 2 <= self.W / rho)

    def write_header(self, nxt):
        if nxt is None:
            emit(self.lead, self.last, 0, 0, 0, 0, 0)
            return False
        extend = nxt.W > self.W / rho
        require(extend == (self.lead == 1 and self.last == nxt.last))
        cut = max(i for i in range(6) if self.u[i+1] / rho <= nxt.u[1])
        require(self.u[cut+1] / rho == nxt.u[1])
        drop = int(self.lead != 0)
        for i in range(cut+1, 6):
            require(self.u[i] / rho == nxt.u[i-drop] and self.u[i+1] / rho == nxt.u[i+1-drop])
        require(all(x / rho in nxt.u for x in self.u[6:]))
        offsets = [nxt.u[1] - self.u[h+1] / rho for h in range(cut+1)]
        shifts = [self.widths[h] / rho for h in range(1, cut+1)]
        mesh = isqrt((100*A)**2 // (24**2 * nxt.v))
        emit(self.lead, self.last, int(extend), cut,
             *(ceil(Q * z) for z in offsets + shifts), round(A*nxt.u[1]), mesh)
        return extend

    def write_split(self):
        # A band abutting the active window can split into two at the next stage.
        if self.lead > 1:
            p = self.u[6] * (rho-1) / self.widths[6]
            require(0 < p < 1)
            # Pascal updates give the complete binomial distribution for n+1.
            poly = [1]
            den = 1
            for n in range(97):
                emit(*(-(-Q * x // den) for x in poly))
                a, b = p.numerator, p.denominator
                poly = [(b-a)*x + a*y for x,y in zip(poly+[0], [0]+poly)]
                den *= b


def binom_tail(n, k, a):
    return sum(comb(n,j) * a**j * (1-a)**(n-j) for j in range(k, n+1))


@cache
def rank_integrals():
    """Unweighted acceptance and deficit integrals, in local bin coordinates."""
    rows = []
    for n in range(24):
        N = n+1
        grid = 64 if n <= 2 else 1
        for code in range(grid*N+1):
            q, j = divmod(code, grid)
            a = Rat(j, grid)
            h0 = h1 = Rat(0)
            if j:
                # For the partial rank, the primitive is a binomial tail. Multiplying
                # by the incoming position increases both beta indices (N and q) by one.
                h0 = binom_tail(N,q+1,a) / N
                h1 = Rat(q+1,N*(N+1)) * binom_tail(N+1,q+2,a)
            mass = Rat(q,N) + h0
            offset = Rat(q*(q-1),2*N) + q*h0
            y = Rat(q*(q+1),2*N*(N+1)) + h1
            # Displacement integral from the beta primitive, in its factored form.
            displacement = comb(n,q) * a**(q+1) * (1-a)**(N-q) if j else Rat(0)
            require(displacement == (q+1)*h0 - (N+1)*h1)
            restored = (N*(1-mass) - displacement)/2
            extra = Rat(1,2) - mass + y
            mult = Rat(1)
            if n == 1:
                # 2 times the integral of (1-u)*Pr(reject|u).
                d = 1-a
                if q == 0:
                    mult = 2*(1-d**3)/3 + d**3
                elif q == 1:
                    mult = d*(1-d*d) + 2*d**3/3
                else:
                    mult = Rat(0)
            require(0 <= mass <= 1 and restored >= 0 and extra >= 0)
            rows.append((mass, offset, y, restored, extra, mult))
    return rows


@cache
def action_bytes(edge, w, W, shifted=False):
    proportion = w / W
    ans = []
    for m, o, y, z, e, r in (shifted_rows() if shifted else rank_integrals()):
        words = (m, o, edge*m+w*y, 1-m, z, e, r)
        ans.append(" ".join(str(ceil(Q*proportion*val)) for val in words))
    return "\n".join(ans)


@cache
def shifted_rows():
    # For old lower support c and cut a the accepted length is t.
    rows=[]
    for k in range(1,8):
        c=Rat(k,8)
        for code in range(129):
            q=int(code>=64)
            a=Rat(code-64*q,64)
            mid=max(Rat(0),(a-c)/(1-c))
            B=D=E=mult=Rat(0)
            for l,h in ((Rat(0),mid),(mid,Rat(1))):
                if l==h: continue
                # Simpson is exact on both intervals.
                for v,s in ((l,1),((l+h)/2,4),(h,1)):
                    o=c+(1-c)*v
                    t=max(o,a) if q else min(o,a)
                    z=s*(h-l)/6
                    B+=z*t
                    D+=z*max(Rat(0),t-o)
                    E+=z*t*t/2
                    mult+=2*z*(1-v)*(1-t)
            add=Rat(1,2)-B+E
            require(0<=D<=B<=1 and 0<=mult<=1 and E<=B)
            rows.append((B,D,E,add+(1-c)*mult/2,add,mult))
    return rows


def actions(panel):
    for i in range(1,6):
        print(action_bytes(panel.u[i], panel.widths[i], panel.W))
    for i in range(1,6):
        print(action_bytes(panel.u[i], panel.widths[i], panel.W, True))
    write_upper(*(w / panel.W for w in panel.widths[1:]))
    write_upper(panel.u[1]/panel.W, panel.u[1]**2/(2*panel.W))


def round_weight(x):
    return Rat(ceil(B * x), B)


def ref_primitive(x):
    """Tail area of the reference selector above x."""
    return 4 / (3*x) if x >= 2 else Rat(2,3) + (2-x)*(4-x)/6


class Price:
    """Mixture of uniform laws and the terminal reference, with upper weights."""
    def __init__(self, low, sequence):
        decay = Rat(8,9)
        self.end = decay**len(sequence)
        self.cost = Rat(7,3)
        self.remaining = Rat(1)
        self.parts = {}
        # Insert each initial piece in front of the already-priced suffix.
        for index in reversed(range(len(sequence))):
            a = decay**index
            H = max(low, Rat(sequence[index], 100)) / a
            no_lo, no_hi = survival(a*H/9)
            yes = round_weight(1-no_lo)
            no = round_weight(no_hi)
            passed = self.cost + a*(H/2 + self.integral(H))/9
            self.cost = round_weight(yes*(1+a*H)/2 + no*passed)
            self.remaining = round_weight(no*self.remaining)
            self.parts = {idx:(h, round_weight(u*no)) for idx,(h,u) in self.parts.items()}
            self.parts[index] = (H, yes)
        self.intercept = self.remaining + sum(u for h,u in self.parts.values())
        self.slope = self.remaining*self.end/3 + sum(u/h for h,u in self.parts.values())
        require(self.intercept >= 1)

    def integral(self, x):
        out = self.remaining * ref_primitive(self.end*x) / self.end
        for h,u in self.parts.values():
            if x < h:
                out += u*(h-x)**2 / (2*h)
        return out

    def slope_at(self, x):
        # Negative of left derivative of the selected-height tail.
        t = self.end*x
        smooth = self.remaining*self.end * (Rat(1,3) if t <= 2 else 8/(3*t**3))
        return smooth + sum(u/h for h,u in self.parts.values() if x<=h)

    def row(self, panel, g, virtual=False):
        edges = tuple(g*u for u in panel.u[1:])
        F = [self.integral(x) for x in edges]
        mean = [Rat(0)] * 9
        adjust = [Rat(0)] * 5
        for n,(a,b) in enumerate(zip(edges,edges[1:])):
            if b>a:
                mean[n] = (F[n]-F[n+1]) / (b-a)
                if n<5 and not virtual:
                    adjust[n] = (b-a) * self.slope_at(b)
                    mean[n] -= adjust[n] / 2
        low = self.intercept - edges[0]*self.slope
        base = self.cost + (panel.v/g-1)*F[-1]
        vec = (base, low, *mean, self.slope*g, *adjust)
        require(len(vec)==17 and min(vec)>=0)
        return vec


@cache
def exits(low):
    return tuple(Price(low,m) for m in ((), *menus))


def terminal(panel, g):
    family = exits(panel.u[1])
    write_upper(*family[0].row(panel,g))
    emit(len(menus))
    for option in family[1:]:
        write_upper(*option.row(panel,g))


def extension(panel):
    final = panel.last
    rate = (panel.v - 1)*panel.widths[final]
    m, t = counts(rate,97)
    terminal(panel, Rat(1))
    write_upper(*(b for a,b in m[:96]))
    avg = ref_average(panel.u[final],panel.u[final+1])
    write_upper(t[96][1], rate*t[95][1]*avg)


def ref_average(l, r):
    if l == r:
        return Rat(0)
    if r <= 2:
        return 1-(r+l)/6
    if l >= 2:
        return 4/(3*l*r)
    return (ref_primitive(l)-ref_primitive(r))/(r-l)


def decision_coefficients(panel, g):
    v = panel.v/g
    cloud = 4*(v-1)/(3*panel.W*g)
    active = [p*g for p in panel.u[1:7]]
    ans = [Rat(4,3)+cloud, g/3, active[0]/3]
    ans += [ref_average(panel.u[i]*g, panel.u[i+1]*g) for i in range(1,panel.last+1)]
    ans += [0]*(9-panel.last)
    ans += active[:5] + [b-a for a,b in zip(active,active[1:])]
    ans += [1-1/v] + [min(Rat(4),g*(panel.u[i]+panel.u[i+1])/2)
                       if i<=panel.last else Rat(4) for i in range(6,10)]
    emit(*(round(x*A) for x in ans))


def chords(top, bottom):
    """Represent affine endpoint pairs by (Q*left, Q*(right-left), common denominator)."""
    vectors = []
    for left, right in zip(top,bottom):
        coefs = []
        for a,b in zip(left,right):
            x = a.numerator*b.denominator
            y = b.numerator*a.denominator
            coefs.append((Q*x, Q*(y-x), a.denominator*b.denominator))
        vectors.append(coefs)
    return vectors


def chord_word(pair, intercept, down, up):
    """Ceiling of intercept*a + c*(b-a), using the appropriate endpoint of c."""
    x,d,r = pair
    c = up if d>=0 else down
    u = x*intercept.numerator*c.denominator + d*c.numerator*intercept.denominator
    v = r * c.denominator * intercept.denominator
    return max(0,-(-u//v))


def dates(panel):
    mu = panel.W * block
    atom, tail = counts(mu,15)
    family = exits(panel.u[1])
    g0 = Rat(1)
    def prices(g):
        return [family[0].row(panel,g), family[0].row(panel,g,virtual=True),
                *(opt.row(panel,g) for opt in family[1:])]
    start = prices(g0)
    for _ in range(10):
        g1 = g0 - block
        stop = prices(g1)
        coeff = chords(start,stop)
        for k in range(13):
            active = tail[k][1]
            arrival = tail[k+1][1]
            time = g0*arrival - (k+1)*tail[k+2][0]/panel.W
            require(sum(tail[k+1])>0)
            write_upper(atom[k][1], active, arrival, time, arrival/panel.W)
            lo,hi = (k*z/mu for z in tail[k+1])
            # At the exceptional exit the no-arrival branch is restored. Subtract
            # p_k^lo*b = p_k^lo*a + p_k^lo*(b-a) in a common coordinate basis.
            for n,row in enumerate(coeff):
                if n==2:
                    emit(len(menus))
                subtract = atom[k][0] if n==1 else Rat(0)
                a,b,c = active-subtract,lo-subtract,hi-subtract
                emit(*(chord_word(pair,a,b,c) for pair in row))
            expected = Rat(k+1) * sum(tail[k+2]) / (panel.W * sum(tail[k+1]))
            decision_coefficients(panel,max(g1,min(g0,g0-expected)))
        start,g0 = stop,g1
    require(g0 == 1/rho)


def generate():
    emit(2**59,Q,A,64,5,96,12,24,3,36,10,10)
    emit(ceil(Rat(2**59,44_000_000_000)),ceil(Q/rho))
    calendar = list(map(Stage,range(36))) + [None]
    for panel,nxt in zip(calendar,calendar[1:]):
        expand = panel.write_header(nxt)
        actions(panel)
        panel.write_split()
        terminal(panel,1/rho)
        dates(panel)
        if expand:
            extension(nxt)
    emit(987654321)


if __name__ == "__main__":
    generate()
