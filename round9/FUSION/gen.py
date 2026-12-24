# Generates rigorous double-interval constants for the R32 fixed-source boundary residual.
import sys, math
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 80
PAD = D('1e-45')
N = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
NF = 90
def pi_dec():
    # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    def atan_inv(n):
        x = D(1)/n; x2 = x*x; s = D(0); t = x; k = 0
        while True:
            term = t/(2*k+1)
            if abs(term) < D('1e-75'): break
            s += term if k % 2 == 0 else -term
            t *= x2; k += 1
        return s
    return 16*atan_inv(5) - 4*atan_inv(239)
PI = pi_dec()
assert str(PI).startswith('3.14159265358979323846264338327950288419716939937510')
def sincos(x):
    s = D(0); c = D(0); t = D(1); k = 0
    while True:
        if k % 2 == 0: c += t if (k//2) % 2 == 0 else -t
        else: s += t if (k//2) % 2 == 0 else -t
        k += 1; t = t*x/k
        if k > 20 and abs(t) < D('1e-75'): break
    return s, c
def atanh_s(t):
    s = D(0); p = t; k = 0; t2 = t*t
    while True:
        term = p/(2*k+1)
        if abs(term) < D('1e-75'): break
        s += term; p *= t2; k += 1
    return s
LN2 = 2*atanh_s(D(1)/3)
def ln(y):
    assert y > 0
    e = 0
    while y > D('1.5'): y /= 2; e += 1
    while y < D('0.75'): y *= 2; e -= 1
    return e*LN2 + 2*atanh_s((y-1)/(y+1))
def dn(d):  # outward double interval of decimal d +- PAD
    lo = F(d - PAD); hi = F(d + PAD)
    a = float(lo)
    while F(a) > lo: a = math.nextafter(a, -math.inf)
    b = float(hi)
    while F(b) < hi: b = math.nextafter(b, math.inf)
    return a, b
out = []
def put(name, d):
    a, b = dn(d); out.append('%s %s %s' % (name, a.hex(), b.hex()))
put('PI', PI)
SQ5 = D(5).sqrt()
put('SQ5', SQ5)
# tables over k = 0..N-1 : sin, cos of 2 pi k / N, and L_k = log|2 sin(pi k/N)| (k>0)
for k in range(N):
    x = 2*PI*k/N
    s, c = sincos(x)
    put('S%d' % k, s); put('C%d' % k, c)
    if k > 0:
        sh, ch = sincos(PI*k/N)
        put('L%d' % k, ln(abs(2*sh)))
open('consts_%d.txt' % N, 'w').write('\n'.join(out) + '\n')
# Gauss-Legendre 16 on [-1,1]: rigorous rational enclosures of nodes and weights
def leg(n, x):  # exact P_n(x), P_n'(x) for Fraction x (or interval endpoints)
    p0, p1 = F(1), x
    for k in range(1, n):
        p0, p1 = p1, ((2*k+1)*x*p1 - k*p0)/(k+1)
    dp = n*(x*p1 - p0)/(x*x - 1)
    return p1, dp
n = 16; nodes = []
for i in range(n):
    x = math.cos(math.pi*(i+0.75)/(n+0.5))
    xf = F(x)
    for _ in range(8):
        p, dp = leg(n, xf); xf = xf - p/dp; xf = F(round(xf*10**40), 10**40)
    eps = F(1, 10**32)
    a, b = xf - eps, xf + eps
    pa, _ = leg(n, a); pb, _ = leg(n, b)
    assert pa*pb < 0, 'no sign change'
    nodes.append((a, b))
nodes.sort()
assert all(nodes[i][1] < nodes[i+1][0] for i in range(n-1))
# weight w = 2/((1-x^2) P'(x)^2), enclosed by exact rational interval arithmetic over [a,b]
class RI:
    def __init__(s, lo, hi=None): s.lo = F(lo); s.hi = F(lo if hi is None else hi)
    def _c(o): return o if isinstance(o, RI) else RI(o)
    def __add__(s, o): o = RI._c(o); return RI(s.lo+o.lo, s.hi+o.hi)
    __radd__ = __add__
    def __sub__(s, o): o = RI._c(o); return RI(s.lo-o.hi, s.hi-o.lo)
    def __rsub__(s, o): return RI._c(o) - s
    def __mul__(s, o):
        o = RI._c(o); p = [s.lo*o.lo, s.lo*o.hi, s.hi*o.lo, s.hi*o.hi]; return RI(min(p), max(p))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = RI._c(o); assert o.lo > 0 or o.hi < 0; return s*RI(1/o.hi, 1/o.lo) if o.lo > 0 else s*RI(1/o.hi, 1/o.lo)
    def __rtruediv__(s, o): return RI._c(o)/s
wl = []
for (a, b) in nodes:
    X = RI(a, b)
    p0, p1 = RI(1), X
    for k in range(1, n):
        p0, p1 = p1, ((2*k+1)*X*p1 - k*p0)*F(1, k+1)
    # P_n'(x) = n (P_{n-1}(x) - x P_n(x)) / (1 - x^2)
    om = 1 - X*X
    dp = n*(p0 - X*p1)/om
    W = 2/(om*dp*dp)
    wl.append((W.lo, W.hi))
s_lo = sum(l for l, h in wl); s_hi = sum(h for l, h in wl)
assert s_lo <= 2 <= s_hi
g = []
def fd(fr, down):
    a = float(fr)
    if down:
        while F(a) > fr: a = math.nextafter(a, -math.inf)
    else:
        while F(a) < fr: a = math.nextafter(a, math.inf)
    return a
for (a, b), (wlo, whi) in zip(nodes, wl):
    g.append('GL %s %s %s %s' % (fd(a, 1).hex(), fd(b, 0).hex(), fd(wlo, 1).hex(), fd(whi, 0).hex()))
open('gl16.txt', 'w').write('\n'.join(g) + '\n')
print('ok', N, len(out))
