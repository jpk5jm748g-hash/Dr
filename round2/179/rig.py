"""Rigorous fixed-point ball arithmetic in Python integers (stdlib only).
A ball (X, E) with integers X, E >= 0 denotes the real interval [(X-E)/2^P, (X+E)/2^P].
Every operation returns a ball that contains the exact result for all inputs in the input balls
(truncation errors are counted explicitly). Transcendentals use Taylor series with explicit remainder
bounds; arguments are reduced with a rigorous enclosure of pi (Machin's formula).
to_iv() converts a ball to a binary64 interval [lo, hi] rounded outward (int->float is correctly rounded in
CPython, then one nextafter step outward).
"""
import math
P = 220
S = 1 << P

def ball_int(n):            # exact integer
    return (n << P, 0)

def ball_frac(p, q):        # p/q, q > 0
    X = (p << P) // q
    return (X, 1)

def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[0], a[1] + b[1])
def neg(a): return (-a[0], a[1])

def mul(a, b):
    X = (a[0] * b[0]) >> P
    E = ((abs(a[0]) * b[1] + abs(b[0]) * a[1] + a[1] * b[1]) >> P) + 2
    return (X, E)

def mul_int(a, n): return (a[0] * n, a[1] * abs(n))

def div_int(a, n):          # n > 0 integer
    return (a[0] // n, a[1] // n + 2)

def inv(a):                 # 1/a, a bounded away from 0
    lo, hi = a[0] - a[1], a[0] + a[1]
    assert lo > 0 or hi < 0
    if lo > 0:
        l = (S * S) // hi         # <= S^2/hi
        h = -((-S * S) // lo)     # >= S^2/lo
    else:
        l = (S * S) // lo
        h = -((-S * S) // hi)
        l, h = min(l, h), max(l, h)
    return ((l + h) // 2, (h - l) // 2 + 2)

def div(a, b): return mul(a, inv(b))

def sqrt(a):
    lo, hi = max(a[0] - a[1], 0), a[0] + a[1]
    l = math.isqrt(lo * S)
    h = math.isqrt(hi * S) + 1
    return ((l + h) // 2, (h - l) // 2 + 1)

def _atan_inv(n):           # atan(1/n), n >= 2 integer
    # alternating series; error of truncation <= first omitted term; each term truncated (<= 1 unit each)
    x = S // n; n2 = n * n; s = 0; k = 0; term = x; cnt = 0
    while term:
        s += term // (2 * k + 1) if k % 2 == 0 else -(term // (2 * k + 1))
        term //= n2; k += 1; cnt += 1
    return (s, 2 * cnt + 4)

def _pi():
    a = _atan_inv(5); b = _atan_inv(239)
    return sub(mul_int(a, 16), mul_int(b, 4))
PI = _pi()

def _tdiv(a, b):             # integer division truncating toward zero (error < 1 unit)
    return a // b if a >= 0 else -((-a) // b)

def _tmulP(a, b):            # (a*b)/2^P truncated toward zero
    p = a * b
    return p >> P if p >= 0 else -((-p) >> P)

def _sincos_small(X):
    """sin and cos of the exact fixed-point number X/2^P with |X/2^P| <= 1.
    Alternating series with decreasing terms: truncation error <= first omitted term (< 1 unit when the
    computed term is 0, plus the accumulated per-term rounding), each term carries < 2 units of rounding."""
    assert abs(X) <= S
    x2 = _tmulP(X, X)
    out = []
    for t, k in ((X, 1), (S, 0)):
        acc = 0; n = 0
        while t:
            acc += t
            t = -_tdiv(_tmulP(t, x2), (k + 1) * (k + 2))
            k += 2; n += 1
        # each term inherits the rounding of all previous ones (<= 2 units per step, damped by x^2/((k+1)(k+2)) <= 1/2)
        out.append((acc, 4 * n + 8))
    return out[0], out[1]

def sincos(a):
    """(sin a, cos a) for a ball a (reduction by an integer multiple q of pi/2, with the pi ball error times q)."""
    X = a[0]
    q = _tdiv(2 * X + (PI[0] // 2 if X >= 0 else -(PI[0] // 2)), PI[0])
    r = sub(a, div_int(mul_int(PI, q), 2))
    assert abs(r[0]) <= S, 'reduction failed'
    (s, es), (c, ec) = _sincos_small(r[0])
    s = (s, es + r[1]); c = (c, ec + r[1])      # Lipschitz 1 for the ball radius of r
    m = q % 4
    if m == 0: return s, c
    if m == 1: return c, neg(s)
    if m == 2: return neg(s), neg(c)
    return neg(c), s

def exp(a):
    """exp of a ball with |a| <= 2.  e^x = (e^{x/4})^4, Taylor series for e^{y}, |y| <= 1/2, positive-term
    remainder <= 2 * first omitted term; radius E of the argument via |e^x-e^c| <= e^{|c|+E} E <= 8E."""
    X, E = a
    assert abs(X) <= 2 * S and E < S
    Y = _tdiv(X, 4)                       # |Y - X/4| < 1 unit -> < 2 units in e^y
    t = S; acc = 0; k = 0; n = 0
    while t:
        acc += t; k += 1; t = _tdiv(_tmulP(t, Y), k); n += 1
    b = (acc, 3 * n + 8)
    b = mul(b, b); b = mul(b, b)
    return (b[0], b[1] + 8 * E + 8)

def to_iv(a):
    lo = math.ldexp(float(a[0] - a[1]), -P)
    hi = math.ldexp(float(a[0] + a[1]), -P)
    return math.nextafter(lo, -math.inf), math.nextafter(hi, math.inf)

def from_float(x):
    """exact ball of a binary64 number (P is large enough for the magnitudes used here)."""
    m, e = math.frexp(x)
    mi = int(math.ldexp(m, 53)); ee = e - 53 + P
    assert ee >= 0, 'value too small for exact conversion'
    return (mi << ee, 0)

if __name__ == '__main__':
    for x in (0.5, 3.0, 36 * 1.2, 1100.3):
        s, c = sincos(from_float(x)); print(x, to_iv(s), math.sin(x), to_iv(c), math.cos(x))
    print(to_iv(PI), math.pi)
    print(to_iv(exp(from_float(1.08))), math.exp(1.08))
    print(to_iv(sqrt(ball_frac(2, 1))), math.sqrt(2))
