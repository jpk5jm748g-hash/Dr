#!/usr/bin/env python3
"""470: certified Pierson-Moskowitz (PM) results for the R3/R7 thirteen-state toroidal WEC model by direct interval
integration against |H|^2 (the computation that round 1 named as the missing step).

Model (book Secs. 2-3, 8.1 (38)-(43), 13.1-13.2 (58)-(67), 17.2 nominal box centre): R = 4.0 m, a = 1.8 m, h = 40 m,
rho = 1025, g = 9.81; m_h = 2 rho pi^2 R a^2, K_h = rho g 4 pi R a, b0 = rho 4 pi R a sqrt(g a), b1 = 1.2 b0, b_v = 0.08 b0,
tau = 2 sqrt(a/g); blade B = E b t^3/12 (E = 70 GPa, b = .5, t = .16), N = 10 kN, L = 2 pi R, k_M = 1/(2R),
K_q = L (B k_M^4 - N k_M^2), m_q = 25 L, b_q = 3500 R/7, g_c = 0.1 sqrt(K_h K_q), lambda = 0.2, K_e = 1000, R_c = 2,
L_e = 0.15, eta_inv = 0.94, P_aux = 180 W; second radiation channel beta = 0.10, eps = 0.20, tau_2 = 1.70 tau;
causal forcing Gamma_c(s) = theta C* s tau/(1 + s tau)^4, theta = 0.95, C* = sqrt(8 rho g b1 f*), f* = min f (eq. 66).
Frequency response at s = -i omega:
  [M s^2 + D s + K + s Z_r(s) + K_e^2 s d d^T/(L_e s + R_c + R_L)] x = e_1 Gamma_c(s),  i = K_e s d^T x/(L_e s + R_c + R_L).
Channels: Z = z, Q = sqrt2 q, Y = eta - z, I = i.  PM spectrum (4): S(w) = 5 Hs^2 wp^4/(16 w^5) exp(-1.25 (wp/w)^4).
Certified quantities: m0_X = int S|H_X|^2, m2_X = int w^2 S|H_X|^2 for the four channels; mean load power R_L m0_I,
net = eta_inv R_L m0_I - P_aux; Theorem 5 (two-sided Rice, union over the four channels) 365-day risk upper bound.

Rigour: interval arithmetic in binary64 with one-ulp outward widening of every + - * / sqrt (IEEE correct rounding),
exp widened by 4 ulp (libm assumption, as round 1).  Quadrature: on each panel [a,b],
  int_a^b g = (b-a) g(m) + R,  |R| <= (b-a)^3/24 sup|g''|,  g'' enclosed by second-order interval Taylor jets in w.
Low tail [0, w_lo]: int_0^w S = (Hs^2/16) exp(-1.25 (wp/w)^4) exactly, times sup|H|^2 (interval over panels of
[w_lo/2^k ...] down to an explicit bound); high tail [w_hi, inf): explicit decay bounds (see tail()).
  i470.py shard <RL> <k> <K> <out.json>     panels with index = k mod K of the main range [W_LO, W_HI]
  i470.py merge <RL> <dir> <out.json> <Hs> ...   sums, tails, power and risk; exit 0 iff complete"""
import sys, json, math, os
from fractions import Fraction as Fr

# ---------------------------------------------------------------- outward-rounded intervals
nd = lambda x: math.nextafter(x, -math.inf); nu = lambda x: math.nextafter(x, math.inf)
class I:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=None): s.a = float(a); s.b = float(a if b is None else b)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(nd(s.a + o.a), nu(s.b + o.b))
    __radd__ = __add__
    def __neg__(s): return I(-s.b, -s.a)
    def __sub__(s, o): o = o if isinstance(o, I) else I(o); return I(nd(s.a - o.b), nu(s.b - o.a))
    def __rsub__(s, o): return I(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b); return I(nd(min(p)), nu(max(p)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        if o.a <= 0 <= o.b: raise ZeroDivisionError('interval division by an interval containing 0')
        p = (s.a / o.a, s.a / o.b, s.b / o.a, s.b / o.b); return I(nd(min(p)), nu(max(p)))
    def __rtruediv__(s, o): return I(o) / s
    def sq(s):
        if s.a >= 0: return I(nd(s.a * s.a), nu(s.b * s.b))
        if s.b <= 0: return I(nd(s.b * s.b), nu(s.a * s.a))
        return I(0., nu(max(s.a * s.a, s.b * s.b)))
    def mag(s): return max(abs(s.a), abs(s.b))
    def hull(s, o): return I(min(s.a, o.a), max(s.b, o.b))
    def __repr__(s): return '[%.17g, %.17g]' % (s.a, s.b)
def isqrt(x): assert x.a >= 0; return I(nd(math.sqrt(x.a)), nu(math.sqrt(x.b)))
def iexp(x):
    lo = math.exp(x.a); hi = math.exp(x.b)
    for _ in range(4): lo = nd(lo); hi = nu(hi)
    return I(max(lo, 0.), hi)
PI = I(3.141592653589793, 3.1415926535897936)

# ---------------------------------------------------------------- complex intervals and order-2 jets in w
class C:
    __slots__ = ('r', 'i')
    def __init__(s, r, i=None): s.r = r if isinstance(r, I) else I(r); s.i = (i if isinstance(i, I) else I(i)) if i is not None else I(0.)
    def __add__(s, o): o = o if isinstance(o, C) else C(o); return C(s.r + o.r, s.i + o.i)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, C) else C(o); return C(s.r - o.r, s.i - o.i)
    def __rsub__(s, o): return C(o) - s
    def __neg__(s): return C(-s.r, -s.i)
    def __mul__(s, o):
        if isinstance(o, (I, int, float)): return C(s.r * o, s.i * o)
        return C(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, (I, int, float)): return C(s.r / o, s.i / o)
        d = o.r.sq() + o.i.sq(); return C((s.r * o.r + s.i * o.i) / d, (s.i * o.r - s.r * o.i) / d)
    def abs2(s): return s.r.sq() + s.i.sq()
class Jt:
    """f, f', f'' (complex intervals)."""
    __slots__ = ('v', 'd', 'e')
    def __init__(s, v, d, e): s.v, s.d, s.e = v, d, e
    @staticmethod
    def k(c): c = c if isinstance(c, C) else C(c); return Jt(c, C(0.), C(0.))
    def __add__(s, o): o = o if isinstance(o, Jt) else Jt.k(o); return Jt(s.v + o.v, s.d + o.d, s.e + o.e)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Jt) else Jt.k(o); return Jt(s.v - o.v, s.d - o.d, s.e - o.e)
    def __rsub__(s, o): return Jt.k(o) - s
    def __mul__(s, o):
        if not isinstance(o, Jt): return Jt(s.v * o, s.d * o, s.e * o)
        return Jt(s.v * o.v, s.d * o.v + s.v * o.d, s.e * o.v + (s.d * o.d) * 2. + s.v * o.e)
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, Jt): return Jt(s.v / o, s.d / o, s.e / o)
        q = s.v / o.v; qd = (s.d - q * o.d) / o.v; qe = (s.e - (qd * o.d) * 2. - q * o.e) / o.v
        return Jt(q, qd, qe)
    def abs2(s):   # |f|^2 = fr^2 + fi^2 as a real jet (in the .v.r slots)
        r, i = s.v.r, s.v.i; rd, id_ = s.d.r, s.d.i; re, ie = s.e.r, s.e.i
        v = r.sq() + i.sq(); d = (r * rd + i * id_) * 2.; e = (rd.sq() + id_.sq() + r * re + i * ie) * 2.
        return (v, d, e)
def rj_mul(x, y): return (x[0] * y[0], x[1] * y[0] + x[0] * y[1], x[2] * y[0] + (x[1] * y[1]) * 2. + x[0] * y[2])

# ---------------------------------------------------------------- model constants (intervals from the declared decimals)
rho, g, h = I(1025.), I(9.81), I(40.)
R, a = I(4.0), I(1.8)
md = rho * PI.sq() * R * a.sq(); mh = md * 2.; Aw = PI * 4. * R * a; Kh = rho * g * Aw
b0 = rho * Aw * isqrt(g * a); b1 = b0 * 1.2; bv = b0 * I(0.08); tau = isqrt(a / g) * 2.
Ey = I(70e9); Iy = I(0.5) * I(0.16) * I(0.16) * I(0.16) / 12.; Bb = Ey * Iy; Nax = I(10e3); Lb = PI * 2. * R; kM = 1. / (R * 2.)
Kq = Lb * (Bb * kM.sq().sq() - Nax * kM.sq()); mq = Lb * 25.; bq = R * 3500. / 7.
gc = isqrt(Kh * Kq) * I(0.1); lam = I(0.2); Ke = I(1000.); Rc = I(2.); Le = I(0.15); eta_inv = I(0.94); Paux = I(180.)
beta, eps, theta = I(0.1), I(0.2), I(0.95); b2 = b1 * beta; t1 = tau; t2 = tau * I(1.7); dh = isqrt(g / h)
SQ2 = isqrt(I(2.))


def fstar():
    """f(w) = g^2 (1+(w tau)^2)^2 / (2 w (w+dh)^2) has a unique positive critical point w* (Descartes); bracket it
    by a sign change of p(w) = tau^2 w^2 (w + 3 dh) - 3 w - dh and enclose f* = min f by monotonicity of f on the
    two sides: f* = f(w*) in [min over the bracket of f lower, f(any point in bracket) upper]."""
    p = lambda w: tau.sq() * w * w * (w + dh * 3.) - w * 3. - dh
    lo, hi = 1.0, 2.0
    assert p(I(lo)).b < 0 < p(I(hi)).a
    for _ in range(60):
        m = (lo + hi) / 2; v = p(I(m))
        if v.b < 0: lo = m
        elif v.a > 0: hi = m
        else: break
    W = I(lo, hi)
    f = lambda w: g.sq() * (I(1.) + (w * tau).sq()).sq() / (w * (w + dh).sq() * 2.)
    up = f(I((lo + hi) / 2)).b                          # f* <= f(any point)
    # lower: on [lo, hi] f >= g^2 (1+(lo tau)^2)^2 / (2 hi (hi+dh)^2)
    low = (g.sq() * (I(1.) + (I(lo) * tau).sq()).sq() / (I(hi) * (I(hi) + dh).sq() * 2.)).a
    return I(low, up), W
FSTAR, WSTAR = fstar()
Cst = isqrt(rho * g * b1 * FSTAR * 8.)


def transfer(w, RL):
    """jets (in w) of x0, x1, i at s = -i w; w is an interval (jet base point / panel)."""
    s = Jt(C(I(0.), -w), C(I(0.), I(-1.)), C(0.))
    one = Jt.k(1.)
    Z1 = (s * b1 * t1) / ((one + s * t1) * (one + s * t1))
    Z2 = (s * b2 * t2) / ((one + s * t2) * (one + s * t2))
    ze = s * Le + (Rc + RL)
    kk = (s * Ke.sq()) / ze
    s2 = s * s
    A00 = s2 * mh + s * bv + Kh + s * (Z1 + Z2 * eps.sq()) + kk
    A01 = Jt.k(C(gc)) + s * (Z2 * eps) - kk * lam
    A11 = s2 * mq + s * bq + Kq + s * Z2 + kk * lam.sq()
    G = (s * theta * Cst * t1) / ((one + s * t1) * (one + s * t1) * (one + s * t1) * (one + s * t1))
    det = A00 * A11 - A01 * A01
    x0 = G * A11 / det; x1 = (Jt.k(0.) - G * A01) / det
    cur = (s * Ke * (x0 - x1 * lam)) / ze
    return x0, x1, cur


def spec_jet(w, Tp=I(5.5)):
    """PM spectrum at Hs = 1 as a real jet in w: S = c w^-5 exp(-k w^-4), c = 5 wp^4/16, k = 1.25 wp^4."""
    wp = PI * 2. / Tp; wp4 = wp.sq().sq(); c = wp4 * 5. / 16.; k = wp4 * 1.25
    iw = 1. / w; e = iexp(-(k * iw.sq().sq()))
    v = c * iw.sq().sq() * iw * e
    # d/dw: S (-5/w + 4k/w^5);  d2: S [(-5/w + 4k/w^5)^2 + 5/w^2 - 20 k/w^6]
    q = -(iw * 5.) + k * 4. * iw.sq().sq() * iw
    d = v * q; e2 = v * (q.sq() + iw.sq() * 5. - k * 20. * iw.sq().sq() * iw.sq())
    return (v, d, e2)


NAMES = ['Z', 'Q', 'Y', 'I']
def dec(x): v = float(x); return I(nd(v), nu(v))      # encloses the decimal input
def integrands(w, RL):
    """real jets of S|H_X|^2 and w^2 S|H_X|^2 for X in Z, Q, Y, I (Hs = 1)."""
    x0, x1, cur = transfer(w, RL)
    S = spec_jet(w); W2 = (w.sq(), w * 2., I(2.))
    hs = [x0, x1 * SQ2, Jt.k(1.) - x0, cur]
    out = []
    for H in hs:
        a2 = H.abs2(); g0 = rj_mul(S, a2); out.append(g0); out.append(rj_mul(W2, g0))
    return out


W_LO, W_HI, NPAN = 0.08, 160.0, 12000
def panels():
    # geometric-ish spacing: denser near the resonances (0.3 .. 4 rad/s)
    edges = [W_LO]; w = W_LO
    sc = float(os.environ.get('PANEL_SCALE', '1'))
    while w < W_HI:
        step = sc * (0.0025 if w < 6 else 0.01 * w / 6 if w < 40 else 0.005 * w)
        w = min(W_HI, w + step); edges.append(w)
    return edges


def panel_integral(a_, b_, RL):
    m = (a_ + b_) / 2; wl = I(b_) - I(a_)
    mid = integrands(I(m), RL); rng = integrands(I(a_, b_), RL)
    out = []
    for (v, _, _), (_, _, e) in zip(mid, rng):
        err = wl * wl * wl * e.mag() / 24.
        out.append(wl * v + I(-err.b, err.b))
    return out


def tails(RL):
    """Low tail [0, W_LO] and high tail [W_HI, inf) for Hs = 1, each of the 8 integrands (upper bounds; lower 0)."""
    wp = PI * 2. / I(5.5); wp4 = wp.sq().sq()
    # low: sup |H|^2 over (0, W_LO]: H_Z, H_Q, H_I -> 0 as w -> 0 (forcing ~ s); bound by interval panels on
    # [W_LO 2^-k-1, W_LO 2^-k], k = 0..40, plus (0, W_LO 2^-41] where |Gamma_c| <= theta C* w tau and the system
    # matrix tends to K (positive definite); a direct interval evaluation on [1e-300, W_LO 2^-41] is used.
    sup = [I(0.)] * 4; lo_edge = W_LO
    for k in range(42):
        aa = lo_edge / 2 if k < 41 else 1e-300
        x0, x1, cur = transfer(I(aa, lo_edge), RL)
        for j, H in enumerate([x0, x1 * SQ2, Jt.k(1.) - x0, cur]): sup[j] = sup[j].hull(H.v.abs2())
        lo_edge = aa
    mass_lo = iexp(-(wp4 * 1.25 / I(W_LO).sq().sq())) / 16.                          # int_0^W_LO S (Hs = 1), exact formula
    low = []
    for j in range(4): low += [mass_lo * sup[j].b, mass_lo * sup[j].b * W_LO ** 2]
    # high: for w >= W_HI: S <= c w^-5 (c = 5 wp^4/16); |H_X|^2 <= sup over [W_HI, inf) via panels in u = 1/w is not
    # available in this jet code, so use the bound |H|^2 <= M_X valid on [W_HI, 2^20 W_HI] by interval panels and,
    # beyond, the explicit decay |Gamma_c| <= theta C*/(w tau)^3, sigma_min(A) >= w^2 min(m) - w (|D|+|Zr|+Ke^2/Le)-|K|.
    c = wp4 * 5. / 16.; supH = [I(0.)] * 4; e_ = W_HI
    for k in range(20):
        x0, x1, cur = transfer(I(e_, 2 * e_), RL)
        for j, H in enumerate([x0, x1 * SQ2, Jt.k(1.) - x0, cur]): supH[j] = supH[j].hull(H.v.abs2())
        e_ *= 2
    WB = e_
    # beyond WB: |x| <= |G|/sigma_min(A); A = s^2 M + O(w): sigma_min >= w^2 min(mh,mq) - w*Dsum - Ksum
    Dsum = (bv + bq + b1 + b2 * 2. + Ke.sq() / Le).b; Ksum = (Kh + Kq + gc * 2.).b; mmin = min(mh.a, mq.a)
    sig = WB * WB * mmin - WB * Dsum - Ksum; assert sig > 0
    Gb = (theta * Cst).b / (WB * tau.a) ** 3
    xb = Gb / sig * 2                                                                   # |x0|, |x1| (generous)
    ib = (Ke.b * WB * (xb + xb * lam.b)) / (WB * Le.a - Rc.b - RL.b)
    beyond = [xb * xb, 2 * xb * xb, (1 + xb) ** 2, ib * ib]
    high = []
    for j in range(4):
        M_ = max(supH[j].b, beyond[j])
        # int_W^inf c w^-5 = c/(4 W^4);  int_W^inf w^2 c w^-5 = c/(2 W^2)
        high += [c * M_ / (4 * W_HI ** 4), c * M_ / (2 * W_HI ** 2)]
    return low, high


def main():
    if sys.argv[1] == 'shard':
        RL = dec(sys.argv[2]); k, K = int(sys.argv[3]), int(sys.argv[4]); E = panels(); acc = [I(0.)] * 8; npn = 0
        for p in range(len(E) - 1):
            if p % K != k: continue
            for j, v in enumerate(panel_integral(E[p], E[p + 1], RL)): acc[j] = acc[j] + v
            npn += 1
        os.makedirs(os.path.dirname(os.path.abspath(sys.argv[5])), exist_ok=True)
        json.dump(dict(RL=sys.argv[2], shard=k, nshards=K, panels=npn, total_panels=len(E) - 1, sums=[[x.a, x.b] for x in acc]), open(sys.argv[5], 'w'))
        print('shard %d/%d: %d panels' % (k, K, npn))
    elif sys.argv[1] == 'merge':
        import glob
        RLs = sys.argv[2]; RL = dec(RLs); fs = [json.load(open(f)) for f in glob.glob(os.path.join(sys.argv[3], '**', 'i470_*.json'), recursive=True)]
        fs = [f for f in fs if f['RL'] == RLs]
        ks = sorted({f['shard'] for f in fs}); K = fs[0]['nshards'] if fs else 0
        if not fs or ks != list(range(K)) or sum(f['panels'] for f in fs if True) < fs[0]['total_panels']:
            print('INCOMPLETE: shards', ks, 'of', K); sys.exit(1)
        seen = {}
        for f in fs: seen[f['shard']] = f
        acc = [I(0.)] * 8
        for f in seen.values():
            for j in range(8): acc[j] = acc[j] + I(*f['sums'][j])
        low, high = tails(RL)
        mom = [acc[j] + I(0., nu((I(0.) + low[j] + high[j]).b)) for j in range(8)]
        res = dict(item='470', label='interval (binary64 outward, exp 4 ulp)', RL=RLs, fstar=[FSTAR.a, FSTAR.b], Cstar=[Cst.a, Cst.b],
                   moments_Hs1={NAMES[j // 2] + ('_m0' if j % 2 == 0 else '_m2'): [mom[j].a, mom[j].b] for j in range(8)}, cases=[])
        Tyear = 365 * 86400.; u = dict(Z=1.08, Q=0.45, Y=1.80, I=80.0)
        def risk_upper(Hs):
            H2 = Hs.sq(); r = I(0.)
            for j, X in enumerate(NAMES):
                sg = isqrt(mom[2 * j] * H2); sd = isqrt(mom[2 * j + 1] * H2); U = I(u[X]); z = U / (sg * SQ2)
                ef = math.erfc(z.a) * (1 + 1e-14) + 1e-300
                r = r + I(0., ef) + I(Tyear) * I(sd.b) / (PI * I(sg.a)) * iexp(-(U.sq() / (I(sg.b).sq() * 2.)))
            return r.b
        # PM 365-day 1 % ceiling (Theorem 5 summed over the four channels; the bound is increasing in Hs because
        # sigma, sigma_dot scale with Hs, erfc(u/(sqrt2 sigma)) increases with sigma and so does exp(-u^2/(2 sigma^2)))
        lo_, hi_ = 0.5, 1.2
        for _ in range(50):
            mid_ = (lo_ + hi_) / 2
            if risk_upper(dec(repr(mid_))) <= 0.01: lo_ = mid_
            else: hi_ = mid_
        Hc = float('%.6f' % lo_)
        while risk_upper(dec(repr(Hc))) > 0.01: Hc -= 1e-6
        res['PM_1pct_365d_Hs_ceiling'] = Hc; res['risk_at_ceiling_upper'] = risk_upper(dec(repr(Hc)))
        print('RL=%s: certified PM sufficient 365-day 1%% ceiling: every Hs <= %.6f m has Theorem-5 joint bound <= %.6g'
              % (RLs, Hc, res['risk_at_ceiling_upper']))
        ok = True
        for Hs_s in sys.argv[5:]:
            Hs = dec(Hs_s); H2 = Hs.sq()
            m0I = mom[6] * H2; Pl = RL * m0I; Pn = eta_inv * Pl - Paux
            risk = I(0.); per = {}
            for j, X in enumerate(NAMES):
                m0 = mom[2 * j] * H2; m2 = mom[2 * j + 1] * H2; sg = isqrt(m0); sd = isqrt(m2); U = I(u[X])
                z = U / (sg * SQ2)
                # erfc(z) <= exp(-z^2) (z >= 0) is the paper's (50) route; use math.erfc on the lower z with 16-ulp widening
                ef = math.erfc(z.a); ef = ef * (1 + 1e-14) + 1e-300
                cr = I(Tyear) * I(sd.b) / (PI * I(sg.a)) * iexp(-(U.sq() / (I(sg.b).sq() * 2.)))
                b = I(0., ef) + cr; per[X] = dict(sigma=[sg.a, sg.b], sigma_dot=[sd.a, sd.b], bound_upper=b.b); risk = risk + b
            res['cases'].append(dict(Hs=Hs_s, load_W=[Pl.a, Pl.b], net_W=[Pn.a, Pn.b], risk365_upper=min(1.0, risk.b), channels=per))
            print('RL=%s Hs=%s: mean load power in [%.6f, %.6f] W, net electric power in [%.6f, %.6f] W, 365-day Theorem-5 joint '
                  'exceedance <= %.6g' % (RLs, Hs_s, Pl.a, Pl.b, Pn.a, Pn.b, min(1.0, risk.b)))
            ok &= Pn.b - Pn.a < 1e-3 * abs(Pn.a)
        json.dump(res, open(sys.argv[4], 'w'), indent=1)
        sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
