/* 117: certified 2-D (E, q) interval quadrature of the Au-backed subgap heat Q_back,subgap (R8 model).
 *
 *   Q = Pref * int_0^{EG} dE  [E dn0(E)] * sum_{s,p} ( int_0^1 kappa^2 E^2 u xi_prop(E,u) du
 *                                                   + int_0^{35} (x/d^2) xi_ev(E,x) dx )  [+ tail x > 35]
 *   Pref = Q_e * Q_e/(4 pi^2 hbar) * (1 - area_fraction),   E dn0 = kTh f(E/kTh) - kTc f(E/kTc),  f(y)=y/(e^y-1).
 *
 * Below the gap InAs is lossless (bot = total = xi exactly) and xi is written in a cancellation-free form:
 *   xi = 16 |Y0|^2 Re(Yh) Re(Yb) |e| / |N|^2,   e = exp(2 i z0 d),
 *   N  = (Y0+Yh)(Y0 D + G) - (Y0-Yh)(Y0 D - G) e,   D = C - i Yb ep S0,   G = Yb C - i S1/ep,
 *   C = cos(zc t), S1 = zc sin(zc t), S0 = sin(zc t)/zc  (entire in zc^2 = a),
 * (equivalent to the archive's Airy formula; checked numerically in check117.py).  eps*k0^2 and 1/eps are
 * written as functions regular at E = 0 (k0 = kappa E).
 *
 * Interval arithmetic: binary64, every endpoint widened outward by nextafter after each + - * / sqrt
 * (correctly rounded IEEE ops).  exp, expm1, cos, sin come from libm and are widened by 4 ulp relative plus
 * 1e-300 absolute: rigour label "interval + libm assumption (<= 4 ulp for exp/expm1/cos/sin)".
 * Adaptive bisection: a box is accepted when (sup - inf) of its integrand enclosure <= tau (density threshold);
 * the shard returns [sum area*inf, sum area*sup] over its E-slab, rounded outward.
 *
 * usage: q117 <shard> <nshards> <tau_ev> <tau_prop> <deadline_s> [spacer_um=0]
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
typedef struct { double a, b; } I;
static double dn(double x) { return nextafter(x, -INFINITY); }
static double upp(double x) { return nextafter(x, INFINITY); }
static I mk(double a, double b) { I r = { dn(a), upp(b) }; return r; }
static I pt(double x) { I r = { x, x }; return r; }
static I add(I x, I y) { return mk(x.a + y.a, x.b + y.b); }
static I sub(I x, I y) { return mk(x.a - y.b, x.b - y.a); }
static I neg(I x) { I r = { -x.b, -x.a }; return r; }
static I mul(I x, I y) {
  double p0 = x.a * y.a, p1 = x.a * y.b, p2 = x.b * y.a, p3 = x.b * y.b;
  double lo = fmin(fmin(p0, p1), fmin(p2, p3)), hi = fmax(fmax(p0, p1), fmax(p2, p3)); return mk(lo, hi);
}
static int BAD;   /* set when an operation is not defined on the box (box must be split) */
static I divi(I x, I y) {
  if (y.a <= 0 && y.b >= 0) { BAD = 1; I r = { -INFINITY, INFINITY }; return r; }
  double p0 = x.a / y.a, p1 = x.a / y.b, p2 = x.b / y.a, p3 = x.b / y.b;
  return mk(fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3)));
}
static I sq(I x) {
  if (x.a >= 0) return mk(x.a * x.a, x.b * x.b);
  if (x.b <= 0) return mk(x.b * x.b, x.a * x.a);
  I r = { 0, upp(fmax(x.a * x.a, x.b * x.b)) }; return r;
}
static I isqrt(I x) { double a = x.a < 0 ? 0 : x.a; if (x.b < 0) { BAD = 1; } return mk(sqrt(a), sqrt(fmax(x.b, 0))); }
static I clamp0(I x) { if (x.a < 0) x.a = 0; if (x.b < 0) x.b = 0; return x; }   /* only where the exact value is >= 0 */
#define LW 4
static double wl(double v) { double r = v - LW * 2.220446049250313e-16 * fabs(v) - 1e-300; return dn(r); }
static double wh(double v) { double r = v + LW * 2.220446049250313e-16 * fabs(v) + 1e-300; return upp(r); }
static I iexp(I x) { return mk(wl(exp(x.a)), wh(exp(x.b))); }                 /* increasing */
static I iexpm1(I x) { return mk(wl(expm1(x.a)), wh(expm1(x.b))); }
static I PI_;
static I icos(I x) {   /* interval cosine: endpoints + interior extrema at k*pi */
  if (x.b - x.a >= 6.3) { I r = { -1, 1 }; return r; }
  double ca = cos(x.a), cb = cos(x.b); double lo = fmin(ca, cb), hi = fmax(ca, cb);
  lo = wl(lo); hi = wh(hi);
  double k0 = floor(x.a / PI_.b) - 1, k1 = ceil(x.b / PI_.a) + 1;
  for (double k = k0; k <= k1; k++) {
    I kp = mul(pt(k), PI_);
    if (kp.b >= x.a && kp.a <= x.b) { if (fmod(fabs(k), 2) == 0) hi = 1; else lo = -1; }
  }
  if (lo < -1) lo = -1; if (hi > 1) hi = 1; I r = { lo, hi }; return r;
}
static I isin(I x) { I h = mul(PI_, pt(0.5)); return icos(sub(x, h)); }   /* sin x = cos(x - pi/2) */
typedef struct { I re, im; } CI;
static CI cpt(I re, I im) { CI r = { re, im }; return r; }
static CI cr(I x) { return cpt(x, pt(0)); }
static CI cadd(CI x, CI y) { return cpt(add(x.re, y.re), add(x.im, y.im)); }
static CI csub(CI x, CI y) { return cpt(sub(x.re, y.re), sub(x.im, y.im)); }
static CI cmul(CI x, CI y) { return cpt(sub(mul(x.re, y.re), mul(x.im, y.im)), add(mul(x.re, y.im), mul(x.im, y.re))); }
static I cabs2(CI x) { return add(sq(x.re), sq(x.im)); }
static CI cdiv(CI x, CI y) {
  I d = cabs2(y); CI n = cmul(x, cpt(y.re, neg(y.im))); return cpt(divi(n.re, d), divi(n.im, d));
}
static CI cmuli(CI x) { return cpt(neg(x.im), x.re); }            /* i*x */
static CI csqrt_up(CI z) {  /* principal sqrt for Im z >= 0 (caller guarantees the exact Im is >= 0) */
  z.im = clamp0(z.im);
  I m = isqrt(add(sq(z.re), sq(z.im)));
  I re = isqrt(clamp0(mul(add(m, z.re), pt(0.5))));
  I im = isqrt(clamp0(mul(sub(m, z.re), pt(0.5))));
  return cpt(re, im);
}
/* ---------------- model constants (exact decimals of the archive) */
static I KAP, KTH, KTC, PREF, D_, T_, Q35;
static I EC;   /* 3.51^2 */
static double SPACER = 0; static double XMAX = 4.0;   /* q d <= XMAX here; q d > XMAX: tail117.py */
static I ival(const char *s) { double v = strtod(s, NULL); return mk(v, v); }  /* decimal -> enclosing interval */
/* gh(E) = 4E - 0.81/(E+0.1i):  eps_h k0^2 = kappa^2 E gh,  1/eps_h = E/gh */
static CI gh(I E) {
  CI den = cpt(E, ival("0.1")); CI t = cdiv(cr(ival("0.81")), den);
  return csub(cr(mul(pt(4), E)), t);
}
/* gb(E) = E - 0.76p/(E+0.053i) + sum f p E/(w^2 - E^2 - i g E),  p = 9.03^2 (Rakic Au, eV) */
static CI gb(I E) {
  I p = sq(ival("9.03"));
  CI r = cr(E);
  r = csub(r, cdiv(cr(mul(ival("0.760"), p)), cpt(E, ival("0.053"))));
  static const char *F[5] = { "0.024", "0.010", "0.071", "0.601", "4.384" };
  static const char *G[5] = { "0.241", "0.345", "0.870", "2.494", "2.214" };
  static const char *W[5] = { "0.415", "0.830", "2.969", "4.304", "13.32" };
  for (int j = 0; j < 5; j++) {
    I w = ival(W[j]), g = ival(G[j]), f = ival(F[j]);
    CI den = cpt(sub(sq(w), sq(E)), neg(mul(g, E)));
    r = cadd(r, cdiv(cr(mul(mul(f, p), E)), den));
  }
  return r;
}
/* C, S0, S1 of a = zc^2 on an interval of a (t = film thickness).
   If a < 0 on the whole box (InAs evanescent), N is linear in (C, S0, S1), so the slab quantities are replaced
   by (1, S0/C, S1/C) = (1, tanh(st)/s, -s tanh(st)), s = sqrt(-a), and xi is multiplied by 1/C^2 = sech^2(st)
   (exact identity; keeps the strong correlation between C, S0, S1 that plain interval arithmetic would lose). */
static I SECH2;
static I tanh_over_y(double y) {   /* g(y) = tanh(y)/y, y >= 0, decreasing, g(0) = 1, g(y) >= 1 - y^2/3 */
  if (y < 1e-4) return mk(1 - y * y / 3, 1);
  I yy = pt(y); I e2 = iexp(neg(mul(pt(2), yy))); I th = divi(neg(iexpm1(neg(mul(pt(2), yy)))), add(pt(1), e2));
  return divi(th, yy);
}
static I sech2(double y) {          /* 4 e^{-2y}/(1+e^{-2y})^2, decreasing in y >= 0 */
  I e2 = iexp(neg(mul(pt(2), pt(y)))); return divi(mul(pt(4), e2), sq(add(pt(1), e2)));
}
static void slab_point(double a, I *C, I *S0, I *S1) {
  if (a == 0) { *C = pt(1); *S0 = T_; *S1 = pt(0); return; }
  if (a > 0) {
    I s = isqrt(pt(a)); I y = mul(s, T_); I c = icos(y), sn = isin(y);
    *C = c; *S0 = divi(sn, s); *S1 = mul(s, sn);
  } else {
    I s = isqrt(pt(-a)); I y = mul(s, T_);
    I ep = iexpm1(y), em = iexpm1(neg(y));
    I ch = add(pt(1), mul(add(ep, em), pt(0.5))); I sh = mul(sub(ep, em), pt(0.5));
    *C = ch; *S0 = divi(sh, s); *S1 = neg(mul(s, sh));
  }
}
static void slab(I a, I *C, I *S0, I *S1) {
  SECH2 = pt(1);
  if (a.b < 0) {
    I slo = isqrt(pt(-a.b)), shi = isqrt(pt(-a.a));          /* s in [slo.a, shi.b] */
    double s0 = slo.a, s1 = shi.b;
    I y0 = mul(pt(s0), T_), y1 = mul(pt(s1), T_);           /* st in [y0.a, y1.b] */
    I g1 = tanh_over_y(y1.b), g0 = tanh_over_y(y0.a);
    *C = pt(1);
    S0->a = mul(T_, g1).a; S0->b = mul(T_, g0).b;            /* tanh(st)/s = t g(st), decreasing in s */
    /* -s tanh(st) is decreasing in s: range [-s1 tanh(s1 t), -s0 tanh(s0 t)] (tanh increasing) */
    I t1 = divi(neg(iexpm1(neg(mul(pt(2), pt(y1.b))))), add(pt(1), iexp(neg(mul(pt(2), pt(y1.b))))));
    I t0 = divi(neg(iexpm1(neg(mul(pt(2), pt(y0.a))))), add(pt(1), iexp(neg(mul(pt(2), pt(y0.a))))));
    S1->a = neg(mul(pt(s1), t1)).a; S1->b = neg(mul(pt(s0), t0)).b;
    I h1 = sech2(y1.b), h0 = sech2(y0.a); SECH2.a = h1.a; SECH2.b = h0.b;
    return;
  }
  I t2 = sq(T_);
  if (mul(pt(a.b), t2).b < 4.0) {          /* monotone region (sqrt(a) t < 2): C, S0 decreasing, S1 increasing in a */
    I Cl, S0l, S1l, Ch, S0h, S1h;
    slab_point(a.a, &Cl, &S0l, &S1l); slab_point(a.b, &Ch, &S0h, &S1h);
    C->a = fmin(Ch.a, Cl.a); C->b = fmax(Cl.b, Ch.b);
    S0->a = fmin(S0h.a, S0l.a); S0->b = fmax(S0l.b, S0h.b);
    S1->a = fmin(S1l.a, S1h.a); S1->b = fmax(S1h.b, S1l.b);
    return;
  }
  if (a.a > 0) {
    I s = isqrt(a); I y = mul(s, T_); I c = icos(y), sn = isin(y);
    *C = c; *S0 = divi(sn, s); *S1 = mul(s, sn); return;
  }
  BAD = 1; C->a = -INFINITY; C->b = INFINITY; *S0 = *C; *S1 = *C;
}
/* integrand density over a box: E in [E], second variable v in [V]; ev = 1 evanescent (v = x = q d), 0 prop (v = u) */
static I density(I E, I V, int ev) {
  BAD = 0;
  I k0 = mul(KAP, E), k02 = sq(k0);
  CI GH = gh(E), GB = gb(E);
  CI ehk = cmul(cr(mul(sq(KAP), E)), GH);      /* eps_h k0^2 */
  CI ebk = cmul(cr(mul(sq(KAP), E)), GB);
  CI ih = cdiv(cr(E), GH), ib = cdiv(cr(E), GB);   /* 1/eps */
  I q, kp2;  CI Y0; I Y02;
  if (ev) { q = divi(V, D_); kp2 = add(k02, sq(q)); Y0 = cpt(pt(0), q); Y02 = sq(q); }
  else { q = mul(k0, V); kp2 = mul(k02, sub(pt(1), sq(V))); Y0 = cr(q); Y02 = sq(q); }
  CI zh = csqrt_up(csub(ehk, cr(kp2))), zb = csqrt_up(csub(ebk, cr(kp2)));
  I a = sub(mul(EC, k02), kp2);
  I C, S0, S1; slab(a, &C, &S0, &S1);
  if (BAD) { I r = { -INFINITY, INFINITY }; return r; }
  /* regularised forms (the common factor q of N is cancelled against |Y0|^2):
     ev  : Nn = 2 d phi (AP + BG) + i (G + BD)(1 + e),  e = exp(-2x), phi = (1-e)/(2x) in (0,1],  AP = -q^2 D
           xi = 16 Re B Re Yb e / |Nn|^2
     prop: Nn = -2i d e^{i th} sinc(th) (AP + BG) + (G + BD)(1 + e),  th = q d, e = e^{2 i th},   AP = q^2 D
           xi = 16 Re B Re Yb / |Nn|^2
     and 0 <= xi <= 1 (passivity; README) is intersected. */
  CI e, c1; I ae;
  if (ev) {
    I m = iexp(neg(mul(pt(2), V))); e = cr(m); ae = m;
    I phi;   /* phi decreasing, phi(0) = 1 */
    { I hi_ = (V.a <= 0) ? pt(1) : divi(neg(iexpm1(neg(mul(pt(2), pt(V.a))))), mul(pt(2), pt(V.a)));
      I lo_ = (V.b <= 0) ? pt(1) : divi(neg(iexpm1(neg(mul(pt(2), pt(V.b))))), mul(pt(2), pt(V.b)));
      phi.a = lo_.a; phi.b = hi_.b; if (phi.b > 1) phi.b = 1; }
    c1 = cr(mul(mul(pt(2), D_), phi));
  } else {
    I th = mul(q, D_); I ph = mul(pt(2), th); e = cpt(icos(ph), isin(ph)); ae = pt(1);
    I snc;   /* sinc decreasing on [0, pi], th <= 0.3 */
    { I hi_ = (th.a <= 0) ? pt(1) : divi(isin(pt(th.a)), pt(th.a));
      I lo_ = (th.b <= 0) ? pt(1) : divi(isin(pt(th.b)), pt(th.b));
      snc.a = lo_.a; snc.b = hi_.b; if (snc.b > 1) snc.b = 1; }
    CI eith = cpt(icos(th), isin(th));
    c1 = cmul(cpt(pt(0), neg(mul(mul(pt(2), D_), snc))), eith);     /* -2 i d sinc e^{i th} */
  }
  I res = pt(0);
  for (int pol = 0; pol < 2; pol++) {
    CI Yh, Yb; I epc;
    if (pol == 0) { Yh = zh; Yb = zb; epc = pt(1); }
    else { Yh = cmul(zh, ih); Yb = cmul(zb, ib); epc = EC; }
    int bad0 = BAD; BAD = 0;
    CI Dd = csub(cr(C), cmuli(cmul(Yb, cr(mul(epc, S0)))));
    CI Gg = csub(cmul(Yb, cr(C)), cmuli(cr(divi(S1, epc))));
    CI AP = ev ? cmul(cr(neg(sq(q))), Dd) : cmul(cr(sq(q)), Dd);
    CI t1 = cmul(c1, cadd(AP, cmul(Yh, Gg)));
    CI t2 = cmul(cadd(Gg, cmul(Yh, Dd)), cadd(cr(pt(1)), e));
    if (ev) t2 = cmuli(t2);
    CI Nn = cadd(t1, t2);
    I num = mul(mul(pt(16), mul(mul(Yh.re, Yb.re), ae)), SECH2);
    I xi = divi(num, cabs2(Nn));
    if (BAD) { xi.a = 0; xi.b = 1; }
    BAD = bad0;
    if (xi.a < 0) xi.a = 0; if (xi.b > 1) xi.b = 1;
    res = add(res, xi);
  }
  /* measure weight */
  I wgt = ev ? divi(V, sq(D_)) : mul(k02, V);
  /* Bose factor E dn0: kT f(E/kT), f decreasing, f(0) = 1 */
  I bose;
  {
    I fh, fc;
    for (int h = 0; h < 2; h++) {
      I kT = h ? KTH : KTC; I y = divi(E, kT); I f;
      /* f(y) = y/expm1(y) is decreasing on [0, inf) with f(0) = 1: f(Y) in [f(y.b), f(y.a)] */
      /* small y: 1 - y/2 <= f(y) <= 1 */
      if (y.b < 1e-8) f.a = dn(1 - y.b); else { I yb = pt(y.b); I fb = divi(yb, iexpm1(yb)); f.a = fb.a; }
      if (y.a < 1e-8) f.b = 1; else { I ya = pt(y.a); I fa = divi(ya, iexpm1(ya)); f.b = fa.b; }
      if (h) fh = mul(kT, f); else fc = mul(kT, f);
    }
    bose = sub(fh, fc);
  }
  return mul(mul(PREF, bose), mul(wgt, res));
}
/* ================= first-order part: interval forward-mode gradient (E, v) of the same integrand ============
 * A box B = [e0,e1] x [v0,v1] with centre m and half-widths:  int_B f = area*f(m) + area*sum_i rad(G_i)*h_i/4*[-1,1],
 * where G = interval enclosure of grad f over B (mean-value form; int_B (x - m) = 0, int_B |x_i - m_i| = area*h_i/4).
 * f(m) is enclosed by density() at the point m.  If the gradient enclosure fails (a quantity not defined or not
 * differentiable on B, e.g. sqrt at 0), the order-0 enclosure area*f(B) is used. */
typedef struct { I v, d0, d1; } D;
static int DBAD;
static D dc(I x) { D r = { x, pt(0), pt(0) }; return r; }
static D dvar(I x, int k) { D r = { x, pt(k == 0), pt(k == 1) }; return r; }
static D dadd(D x, D y) { D r = { add(x.v, y.v), add(x.d0, y.d0), add(x.d1, y.d1) }; return r; }
static D dsub(D x, D y) { D r = { sub(x.v, y.v), sub(x.d0, y.d0), sub(x.d1, y.d1) }; return r; }
static D dneg(D x) { D r = { neg(x.v), neg(x.d0), neg(x.d1) }; return r; }
static D dmul(D x, D y) { D r = { mul(x.v, y.v), add(mul(x.v, y.d0), mul(y.v, x.d0)), add(mul(x.v, y.d1), mul(y.v, x.d1)) }; return r; }
static D dscale(D x, I c) { D r = { mul(x.v, c), mul(x.d0, c), mul(x.d1, c) }; return r; }
static D dchain(I val, I fp, D x) { D r = { val, mul(fp, x.d0), mul(fp, x.d1) }; return r; }   /* f(x): f' enclosure fp */
static D ddiv(D x, D y) {
  int b = BAD; BAD = 0;
  I q = divi(x.v, y.v);
  D r = { q, divi(sub(x.d0, mul(q, y.d0)), y.v), divi(sub(x.d1, mul(q, y.d1)), y.v) };
  if (BAD) DBAD = 1; BAD = b; return r;
}
static D dsq(D x) { I t = mul(pt(2), x.v); D r = { sq(x.v), mul(t, x.d0), mul(t, x.d1) }; return r; }
static D dexp(D x) { I e = iexp(x.v); return dchain(e, e, x); }
typedef struct { D re, im; } CD;
static CD cdp(D re, D im) { CD r = { re, im }; return r; }
static CD cdr(D x) { return cdp(x, dc(pt(0))); }
static CD cdadd(CD x, CD y) { return cdp(dadd(x.re, y.re), dadd(x.im, y.im)); }
static CD cdsub(CD x, CD y) { return cdp(dsub(x.re, y.re), dsub(x.im, y.im)); }
static CD cdmul(CD x, CD y) { return cdp(dsub(dmul(x.re, y.re), dmul(x.im, y.im)), dadd(dmul(x.re, y.im), dmul(x.im, y.re))); }
static CD cdmuli(CD x) { return cdp(dneg(x.im), x.re); }
static D cdabs2(CD x) { return dadd(dsq(x.re), dsq(x.im)); }
static CD cddiv(CD x, CD y) { D d = cdabs2(y); CD n = cdmul(x, cdp(y.re, dneg(y.im))); return cdp(ddiv(n.re, d), ddiv(n.im, d)); }
static CD cdscale(CD x, I c) { return cdp(dscale(x.re, c), dscale(x.im, c)); }
/* principal sqrt (Im z >= 0 exactly): value from csqrt_up, derivative dz/(2w) */
static CD cdsqrt(CD z) {
  CI zv = cpt(z.re.v, z.im.v);
  int b = BAD; BAD = 0; CI w = csqrt_up(zv); if (BAD) DBAD = 1; BAD = b;
  /* 1/(2w) = conj(w)/(2|w|^2) */
  I m2 = cabs2(w); if (m2.a <= 0) { DBAD = 1; m2.a = 0; }
  b = BAD; BAD = 0;
  I ir = divi(w.re, mul(pt(2), m2)), ii = divi(neg(w.im), mul(pt(2), m2));   /* 1/(2w) = ir + i ii */
  if (BAD) DBAD = 1; BAD = b;
  CD r;
  r.re.v = w.re; r.im.v = w.im;
  r.re.d0 = sub(mul(ir, z.re.d0), mul(ii, z.im.d0)); r.im.d0 = add(mul(ir, z.im.d0), mul(ii, z.re.d0));
  r.re.d1 = sub(mul(ir, z.re.d1), mul(ii, z.im.d1)); r.im.d1 = add(mul(ir, z.im.d1), mul(ii, z.re.d1));
  return r;
}
static CD dgh(D E) { CD den = cdp(E, dc(ival("0.1"))); CD t = cddiv(cdr(dc(ival("0.81"))), den); return cdsub(cdr(dscale(E, pt(4))), t); }
static CD dgb(D E) {
  I p = sq(ival("9.03"));
  CD r = cdr(E);
  r = cdsub(r, cddiv(cdr(dc(mul(ival("0.760"), p))), cdp(E, dc(ival("0.053")))));
  static const char *F[5] = { "0.024", "0.010", "0.071", "0.601", "4.384" };
  static const char *G[5] = { "0.241", "0.345", "0.870", "2.494", "2.214" };
  static const char *W[5] = { "0.415", "0.830", "2.969", "4.304", "13.32" };
  for (int j = 0; j < 5; j++) {
    I w = ival(W[j]), g = ival(G[j]), f = ival(F[j]);
    CD den = cdp(dsub(dc(sq(w)), dsq(E)), dneg(dscale(E, g)));
    r = cdadd(r, cddiv(cdr(dscale(E, mul(f, p))), den));
  }
  return r;
}
/* interval polynomial sum_{k=0}^{n} c_k z^k by Horner (c_k intervals) */
static I horner(const I *c, int n, I z) { I r = c[n]; for (int k = n - 1; k >= 0; k--) r = add(mul(r, z), c[k]); return r; }
#define NS 14
static I CS_C[NS + 1], CS_S[NS + 1], CS_DS[NS + 1];   /* (-1)^k/(2k)!, (-1)^k/(2k+1)!, (k+1)(-1)^(k+1)/(2k+3)! */
static void series_init(void) {
  I f = pt(1);                       /* running factorial (interval) */
  I fac[2 * NS + 4]; fac[0] = pt(1);
  for (int n = 1; n < 2 * NS + 4; n++) { f = mul(f, pt(n)); fac[n] = f; }
  for (int k = 0; k <= NS; k++) {
    I s = pt((k & 1) ? -1 : 1);
    CS_C[k] = divi(s, fac[2 * k]); CS_S[k] = divi(s, fac[2 * k + 1]);
    CS_DS[k] = divi(mul(pt(k + 1), neg(s)), fac[2 * k + 3]);
  }
}
/* slab with derivatives in a; regions: tanh (a < -1/t^2), series (|a| t^2 <= 2), trig (a > 1/t^2) */
static void dslab(D a, D *C, D *S0, D *S1, D *H) {
  I t = T_, t2 = sq(T_);
  I at2 = mul(a.v, t2);
  if (at2.b < -1) {
    I Cv, S0v, S1v; int b = BAD; BAD = 0; slab(a.v, &Cv, &S0v, &S1v); if (BAD) DBAD = 1; BAD = b;
    I Hv = SECH2; I s2 = neg(a.v);
    b = BAD; BAD = 0;
    I dS0 = divi(sub(S0v, mul(t, Hv)), mul(pt(2), s2));
    if (BAD) DBAD = 1; BAD = b;
    I dS1 = mul(add(S0v, mul(t, Hv)), pt(0.5));
    I dH = mul(mul(t, Hv), S0v);
    *C = dc(pt(1)); *S0 = dchain(S0v, dS0, a); *S1 = dchain(S1v, dS1, a); *H = dchain(Hv, dH, a);
    return;
  }
  if (at2.a >= -2 && at2.b <= 2) {
    I z = at2;
    I Cv = add(horner(CS_C, NS, z), mk(-1e-25, 1e-25));
    I Sv = add(horner(CS_S, NS, z), mk(-1e-25, 1e-25));
    I S0v = mul(t, Sv), S1v = mul(a.v, S0v);
    I dS0 = mul(mul(t, t2), add(horner(CS_DS, NS - 1, z), mk(-1e-25, 1e-25)));
    I dC = mul(mul(t, pt(-0.5)), S0v);
    I dS1 = mul(add(S0v, mul(t, Cv)), pt(0.5));
    *C = dchain(Cv, dC, a); *S0 = dchain(S0v, dS0, a); *S1 = dchain(S1v, dS1, a); *H = dc(pt(1));
    return;
  }
  if (at2.a > 1) {
    I Cv, S0v, S1v; int b = BAD; BAD = 0; slab(a.v, &Cv, &S0v, &S1v); if (BAD) DBAD = 1; BAD = b;
    I dC = mul(mul(t, pt(-0.5)), S0v);
    I dS1 = mul(add(S0v, mul(t, Cv)), pt(0.5));
    b = BAD; BAD = 0;
    I dS0 = divi(sub(mul(t, Cv), S0v), mul(pt(2), a.v));
    if (BAD) DBAD = 1; BAD = b;
    *C = dchain(Cv, dC, a); *S0 = dchain(S0v, dS0, a); *S1 = dchain(S1v, dS1, a); *H = dc(pt(1));
    return;
  }
  DBAD = 1; *C = dc(pt(0)); *S0 = *C; *S1 = *C; *H = *C;
}
/* phi(x) = (1 - e^{-2x})/(2x) and phi'(x) */
static I PHI_D[30];
static void phi_init(void) {   /* phi'(x) = sum_{k>=1} k (-2)^k x^{k-1}/(k+1)!  -> coefficient of x^j: (j+1)(-2)^{j+1}/(j+2)! */
  I fac = pt(2);   /* (j+2)! */
  for (int j = 0; j < 30; j++) {
    if (j > 0) fac = mul(fac, pt(j + 2));
    double p2 = ldexp(1.0, j + 1) * ((j & 1) ? 1 : -1);    /* (-2)^{j+1} exact */
    PHI_D[j] = divi(mul(pt(j + 1), pt(p2)), fac);
  }
}
static I phi_val(I V) {
  I hi_ = (V.a <= 0) ? pt(1) : divi(neg(iexpm1(neg(mul(pt(2), pt(V.a))))), mul(pt(2), pt(V.a)));
  I lo_ = (V.b <= 0) ? pt(1) : divi(neg(iexpm1(neg(mul(pt(2), pt(V.b))))), mul(pt(2), pt(V.b)));
  I r = { lo_.a, hi_.b }; if (r.b > 1) r.b = 1; return r;
}
static I phi_der(I V) {
  if (V.b <= 0.5 && V.a >= 0) return add(horner(PHI_D, 29, V), mk(-1e-12, 1e-12));   /* tail: |terms j>=30| <= 31*2^31*0.5^29/32! << 1e-12 */
  if (V.a > 0.25) {
    I e = iexp(neg(mul(pt(2), V)));
    int b = BAD; BAD = 0;
    I r = divi(sub(mul(e, add(pt(1), mul(pt(2), V))), pt(1)), mul(pt(2), sq(V)));
    if (BAD) DBAD = 1; BAD = b;
    if (r.b > 0) r.b = 0; if (r.a < -1) r.a = -1;     /* -1 <= phi' <= 0 (phi decreasing, convex, phi'(0) = -1) */
    return r;
  }
  DBAD = 1; return pt(0);
}
/* sinc(th) value/derivative for 0 <= th <= 0.5: sinc' = sum_{k>=1} (-1)^k 2k th^{2k-1}/(2k+1)! */
static I sinc_val(I th) {
  I hi_ = (th.a <= 0) ? pt(1) : divi(isin(pt(th.a)), pt(th.a));
  I lo_ = (th.b <= 0) ? pt(1) : divi(isin(pt(th.b)), pt(th.b));
  I r = { lo_.a, hi_.b }; if (r.b > 1) r.b = 1; return r;
}
static I sinc_der(I th) {
  if (th.a < 0 || th.b > 0.5) { DBAD = 1; return pt(0); }
  /* -th/3 + th^3/30 - th^5/840 + ...: alternating with decreasing terms for th <= 0.5 -> enclose by first two terms + |third| */
  I t3 = mul(sq(th), th);
  I r = add(mul(th, divi(pt(-1), pt(3))), divi(t3, pt(30)));
  I t5 = mul(t3, sq(th)); I rem = divi(t5, pt(840));
  return add(r, mk(-rem.b, 0));
}
/* f(y) = y/expm1(y): derivative enclosure for y >= 0 */
static I bose_fp(I y) {
  if (y.a >= 0 && y.b <= 0.5) {
    I r = add(add(pt(-0.5), divi(y, pt(6))), neg(divi(mul(sq(y), y), pt(180))));
    double R = 3e-4 * pow(y.b, 5) * (1 + 1e-12) + 1e-300;
    return add(r, mk(-R, R));
  }
  if (y.a > 0.25) {
    I em = iexpm1(y), ep = iexp(y);
    int b = BAD; BAD = 0;
    I r = divi(sub(em, mul(y, ep)), sq(em));
    if (BAD) DBAD = 1; BAD = b;
    return r;
  }
  DBAD = 1; return pt(0);
}
/* gradient enclosure of the integrand density over the box (E, V); returns DBAD != 0 on failure */
static D ddensity(I Ei, I Vi, int ev) {
  DBAD = 0;
  D E = dvar(Ei, 0), V = dvar(Vi, 1);
  D k0 = dscale(E, KAP), k02 = dsq(k0);
  CD GH = dgh(E), GB = dgb(E);
  I kap2 = sq(KAP);
  CD ehk = cdmul(cdr(dscale(E, kap2)), GH);
  CD ebk = cdmul(cdr(dscale(E, kap2)), GB);
  CD ih = cddiv(cdr(E), GH), ib = cddiv(cdr(E), GB);
  D q, kp2;
  if (ev) { q = dscale(V, divi(pt(1), D_)); kp2 = dadd(k02, dsq(q)); }
  else { q = dmul(k0, V); kp2 = dmul(k02, dsub(dc(pt(1)), dsq(V))); }
  CD zh = cdsqrt(cdsub(ehk, cdr(kp2))), zb = cdsqrt(cdsub(ebk, cdr(kp2)));
  D a = dsub(dscale(k02, EC), kp2);
  D C, S0, S1, H; dslab(a, &C, &S0, &S1, &H);
  if (DBAD) return dc(pt(0));
  CD e, c1; D ae;
  if (ev) {
    D m = dexp(dscale(V, pt(-2))); e = cdr(m); ae = m;
    D phi = dchain(phi_val(V.v), phi_der(V.v), V);
    c1 = cdr(dscale(phi, mul(pt(2), D_)));
  } else {
    D th = dscale(q, D_); D ph = dscale(th, pt(2));
    I cph = icos(ph.v), sph = isin(ph.v);
    e = cdp(dchain(cph, neg(sph), ph), dchain(sph, cph, ph)); ae = dc(pt(1));
    D snc = dchain(sinc_val(th.v), sinc_der(th.v), th);
    I cth = icos(th.v), sth = isin(th.v);
    CD eith = cdp(dchain(cth, neg(sth), th), dchain(sth, cth, th));
    c1 = cdmul(cdp(dc(pt(0)), dscale(snc, neg(mul(pt(2), D_)))), eith);
  }
  if (DBAD) return dc(pt(0));
  D res = dc(pt(0));
  for (int pol = 0; pol < 2; pol++) {
    CD Yh, Yb; I epc;
    if (pol == 0) { Yh = zh; Yb = zb; epc = pt(1); }
    else { Yh = cdmul(zh, ih); Yb = cdmul(zb, ib); epc = EC; }
    CD Dd = cdsub(cdr(C), cdmuli(cdmul(Yb, cdr(dscale(S0, epc)))));
    CD Gg = cdsub(cdmul(Yb, cdr(C)), cdmuli(cdr(dscale(S1, divi(pt(1), epc)))));
    CD AP = ev ? cdmul(cdr(dneg(dsq(q))), Dd) : cdmul(cdr(dsq(q)), Dd);
    CD t1 = cdmul(c1, cdadd(AP, cdmul(Yh, Gg)));
    CD t2 = cdmul(cdadd(Gg, cdmul(Yh, Dd)), cdadd(cdr(dc(pt(1))), e));
    if (ev) t2 = cdmuli(t2);
    CD Nn = cdadd(t1, t2);
    D num = dmul(dscale(dmul(dmul(Yh.re, Yb.re), ae), pt(16)), H);
    D xi = ddiv(num, cdabs2(Nn));
    res = dadd(res, xi);
  }
  D wgt = ev ? dscale(V, divi(pt(1), sq(D_))) : dmul(k02, V);
  D bose;
  {
    I yh = divi(E.v, KTH), yc = divi(E.v, KTC);
    I fp = sub(bose_fp(yh), bose_fp(yc));
    /* value: same monotone enclosure as density() */
    I fh, fc;
    for (int h = 0; h < 2; h++) {
      I kT = h ? KTH : KTC; I y = divi(E.v, kT); I f;
      if (y.b < 1e-8) f.a = dn(1 - y.b); else { I yb = pt(y.b); I fb = divi(yb, iexpm1(yb)); f.a = fb.a; }
      if (y.a < 1e-8) f.b = 1; else { I ya = pt(y.a); I fa = divi(ya, iexpm1(ya)); f.b = fa.b; }
      if (h) fh = mul(kT, f); else fc = mul(kT, f);
    }
    bose = dchain(sub(fh, fc), fp, E);
  }
  return dscale(dmul(bose, dmul(wgt, res)), PREF);
}
/* ---------------- adaptive first-order quadrature */
typedef struct { double e0, e1, v0, v1; int depth; } Box;
static double t_start, DEADLINE; static int TIMEOUT = 0;
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static long NBOX = 0, NORD0 = 0; static int MAXDEPTH = 0, FAILED = 0;
static double rad(I x) { return upp(0.5 * (x.b - x.a)); }
/* enclosure of int_B f; returns width-per-area (density error) in *err and the split axis (0 = E, 1 = v) */
static I box_integral(double e0, double e1, double v0, double v1, int ev, double *err, int *axis) {
  I area = mul(sub(pt(e1), pt(e0)), sub(pt(v1), pt(v0)));
  I E = { e0, e1 }, Vb = { v0, v1 };
  D g = ddensity(E, Vb, ev);
  I best; double w0 = INFINITY, w1 = INFINITY; int ax0, ax1 = 0;
  /* order 0 from the dual value or from density() on the box */
  I f0;
  if (!DBAD) f0 = g.v; else { f0 = density(E, Vb, ev); if (BAD) { f0.a = -INFINITY; f0.b = INFINITY; } }
  if (f0.a < 0) f0.a = 0;                    /* the integrand is >= 0 (xi >= 0, weights >= 0, E dn0 >= 0) */
  w0 = f0.b - f0.a;
  { double re = (e1 - e0) / 0.36, rv = (v1 - v0) / (ev ? 1.0 : 0.25); ax0 = re > rv ? 0 : 1; }
  I o1 = { -INFINITY, INFINITY };
  if (!DBAD) {
    double em = 0.5 * (e0 + e1), vm = 0.5 * (v0 + v1);
    I fm = density(pt(em), pt(vm), ev);
    if (!BAD) {
      I he = mul(sub(pt(e1), pt(e0)), pt(0.25)), hv = mul(sub(pt(v1), pt(v0)), pt(0.25));
      /* |centre - m| <= ulp: correct the first moment by |c_i| * ulp */
      double ce = 2 * fabs(nextafter(em, INFINITY) - em) + 1e-320, cv = 2 * fabs(nextafter(vm, INFINITY) - vm) + 1e-320;
      I c0 = mul(pt(rad(g.d0)), he), c1 = mul(pt(rad(g.d1)), hv);
      I m0 = mul(pt(fmax(fabs(g.d0.a), fabs(g.d0.b))), pt(ce)), m1 = mul(pt(fmax(fabs(g.d1.a), fabs(g.d1.b))), pt(cv));
      I r = add(add(c0, c1), add(m0, m1));
      o1 = add(fm, mk(-r.b, r.b));
      if (o1.a < 0) o1.a = 0;
      w1 = o1.b - o1.a;
      ax1 = (c0.b > c1.b) ? 0 : 1;
    }
  }
  if (w1 <= w0 && isfinite(w1)) { best = o1; *err = w1; *axis = ax1; } else { best = f0; *err = w0; *axis = ax0; NORD0++; }
  return mul(area, best);
}
static double TAU_ABS = 1e-7;   /* also accept a box whose absolute width is <= TAU_ABS (corner boxes near E = 0) */
static void integrate(double e0, double e1, double v0, double v1, int ev, double tau, double *lo, double *hi) {
  int cap = 1 << 16; Box *st = malloc(sizeof(Box) * cap); int sp = 0;
  st[sp++] = (Box){ e0, e1, v0, v1, 0 };
  double sl = 0, sh = 0;
  while (sp) {
    Box b = st[--sp];
    if ((NBOX & 1023) == 0 && now() - t_start > DEADLINE) { TIMEOUT = 1; sl = -INFINITY; sh = INFINITY; break; }
    double err; int axis;
    I c = box_integral(b.e0, b.e1, b.v0, b.v1, ev, &err, &axis); NBOX++;
    if (!(err <= tau) && !(c.b - c.a <= TAU_ABS)) {
      if (b.depth >= 70) { fprintf(stderr, "depth limit at box E[%.17g,%.17g] v[%.17g,%.17g] err=%g\n", b.e0, b.e1, b.v0, b.v1, err); FAILED = 1; sl = -INFINITY; sh = INFINITY; break; }
      if (sp + 2 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
      if (axis == 0) { double m = 0.5 * (b.e0 + b.e1); st[sp++] = (Box){ b.e0, m, b.v0, b.v1, b.depth + 1 }; st[sp++] = (Box){ m, b.e1, b.v0, b.v1, b.depth + 1 }; }
      else { double m = 0.5 * (b.v0 + b.v1); st[sp++] = (Box){ b.e0, b.e1, b.v0, m, b.depth + 1 }; st[sp++] = (Box){ b.e0, b.e1, m, b.v1, b.depth + 1 }; }
      continue;
    }
    if (b.depth > MAXDEPTH) MAXDEPTH = b.depth;
    sl = dn(sl + c.a); sh = upp(sh + c.b);
  }
  free(st); *lo = sl; *hi = sh;
}
int main(int argc, char **argv) {
  PI_ = mk(3.141592653589793, 3.1415926535897936);   /* binary64 neighbours of pi: 3.141592653589793 < pi < next */
  series_init(); phi_init();
  I Qe = ival("1.602176634e-19"), HB = ival("1.054571817e-34"), Cl = ival("299792458"), KB = ival("1.380649e-23");
  KAP = divi(Qe, mul(HB, Cl));
  I kbev = divi(KB, Qe);
  KTH = mul(kbev, pt(800)); KTC = mul(kbev, pt(300));
  D_ = ival("150e-9"); T_ = ival("3e-6"); EC = sq(ival("3.51"));
  I af = divi(mul(mul(pt(4), PI_), sq(ival("12e-6"))), sq(ival("0.005")));
  PREF = mul(mul(Qe, divi(Qe, mul(mul(pt(4), sq(PI_)), HB))), sub(pt(1), af));
  if (argc == 7 && (argv[1][0] == 'p' || argv[1][0] == 'g')) {   /* p|g E0 E1 V0 V1 ev : density / gradient enclosure */
    I E = { atof(argv[2]), atof(argv[3]) }, V = { atof(argv[4]), atof(argv[5]) };
    if (argv[1][0] == 'p') { I f = density(E, V, atoi(argv[6])); printf("%.17g %.17g bad=%d\n", f.a, f.b, BAD); }
    else { D g = ddensity(E, V, atoi(argv[6])); printf("%.17g %.17g  %.17g %.17g  %.17g %.17g dbad=%d\n", g.v.a, g.v.b, g.d0.a, g.d0.b, g.d1.a, g.d1.b, DBAD); }
    return 0;
  }
  if (argc < 6) { fprintf(stderr, "usage: %s K s ev|prop tau deadline_s [nv j]\n", argv[0]); return 2; }
  int K = atoi(argv[1]), s = atoi(argv[2]); int ev = argv[3][0] == 'e'; double tau = atof(argv[4]); DEADLINE = atof(argv[5]);
  int nv = argc > 7 ? atoi(argv[6]) : 1, jv = argc > 7 ? atoi(argv[7]) : 0;
  if (getenv("TAU_ABS")) TAU_ABS = atof(getenv("TAU_ABS"));
  if (K <= 0 || (K & (K - 1)) || s < 0 || s >= K || nv <= 0 || (nv & (nv - 1)) || jv < 0 || jv >= nv) { fprintf(stderr, "bad K/s/nv/j\n"); return 2; }
  t_start = now();
  /* E-slab s of K: [(s*EG)/K, ((s+1)*EG)/K] with EG = binary64(0.36); K a power of two, so the slabs of every K nest
     exactly and tile [0, EG].  v-piece j of nv: [j*VM/nv, (j+1)*VM/nv], VM = 4 (ev) or 1 (prop), exact dyadics. */
  double EG = 0.36, VM = ev ? XMAX : 1.0;
  double e0 = ((double)s * EG) / K, e1 = ((double)(s + 1) * EG) / K;
  double v0 = (jv * VM) / nv, v1 = ((jv + 1) * VM) / nv;
  double lo, hi;
  integrate(e0, e1, v0, v1, ev, tau, &lo, &hi);
  char slo[40], shi[40];
  if (isfinite(lo)) snprintf(slo, 40, "%.17g", lo); else snprintf(slo, 40, "%s", lo > 0 ? "Infinity" : "-Infinity");
  if (isfinite(hi)) snprintf(shi, 40, "%.17g", hi); else snprintf(shi, 40, "%s", hi > 0 ? "Infinity" : "-Infinity");
  printf("{\"K\": %d, \"s\": %d, \"part\": \"%s\", \"nv\": %d, \"j\": %d, \"E0\": %.17g, \"E1\": %.17g, \"v0\": %.17g, \"v1\": %.17g, "
         "\"lo\": %s, \"hi\": %s, \"boxes\": %ld, \"order0_boxes\": %ld, \"maxdepth\": %d, \"failed\": %d, \"timeout\": %d, "
         "\"seconds\": %.1f, \"tau\": %g}\n",
         K, s, ev ? "ev" : "prop", nv, jv, e0, e1, v0, v1, slo, shi, NBOX, NORD0, MAXDEPTH, FAILED, TIMEOUT, now() - t_start, tau);
  return (FAILED || TIMEOUT) ? 1 : 0;
}
