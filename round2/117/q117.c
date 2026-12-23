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
/* ---------------- adaptive quadrature */
typedef struct { double e0, e1, v0, v1; int depth; } Box;
static double t_start, DEADLINE; static int TIMEOUT = 0;
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static long NBOX = 0; static int MAXDEPTH = 0, FAILED = 0;
static void integrate(double e0, double e1, double v0, double v1, int ev, double tau, double *lo, double *hi) {
  int cap = 1 << 20; Box *st = malloc(sizeof(Box) * cap); int sp = 0;
  st[sp++] = (Box){ e0, e1, v0, v1, 0 };
  double sl = 0, sh = 0;
  while (sp) {
    Box b = st[--sp];
    if ((NBOX & 4095) == 0 && now() - t_start > DEADLINE) { TIMEOUT = 1; break; }
    I E = { b.e0, b.e1 }, V = { b.v0, b.v1 };
    I f = density(E, V, ev); NBOX++;
    I area = mul(sub(pt(b.e1), pt(b.e0)), sub(pt(b.v1), pt(b.v0)));
    double w = f.b - f.a;
    if (!(w <= tau) || BAD) {
      if (b.depth >= 60) { fprintf(stderr, "depth limit at box E[%.17g,%.17g] v[%.17g,%.17g] f=[%g,%g] bad=%d\n", b.e0, b.e1, b.v0, b.v1, f.a, f.b, BAD); FAILED = 1; sl = -INFINITY; sh = INFINITY; break; }
      if (sp + 2 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
      /* split the longer side in relative terms */
      double re = (b.e1 - b.e0) / 0.36, rv = (b.v1 - b.v0) / (ev ? 1.0 : 0.25);
      if (re > rv) { double m = 0.5 * (b.e0 + b.e1); st[sp++] = (Box){ b.e0, m, b.v0, b.v1, b.depth + 1 }; st[sp++] = (Box){ m, b.e1, b.v0, b.v1, b.depth + 1 }; }
      else { double m = 0.5 * (b.v0 + b.v1); st[sp++] = (Box){ b.e0, b.e1, b.v0, m, b.depth + 1 }; st[sp++] = (Box){ b.e0, b.e1, m, b.v1, b.depth + 1 }; }
      continue;
    }
    if (b.depth > MAXDEPTH) MAXDEPTH = b.depth;
    I c = mul(area, f); sl = dn(sl + c.a); sh = upp(sh + c.b);
  }
  free(st); *lo = sl; *hi = sh;
}
int main(int argc, char **argv) {
  if (argc == 7 && argv[1][0] == 'p') {   /* point/box mode: p E0 E1 V0 V1 ev  -> density enclosure */
    PI_ = mk(3.141592653589793, 3.1415926535897936); goto init; }
  if (argc < 6) { fprintf(stderr, "usage: %s shard nshards tau_ev tau_prop deadline_s\n", argv[0]); return 2; }
  PI_ = mk(3.141592653589793, 3.1415926535897936);   /* binary64 neighbours of pi: 3.141592653589793 < pi < next */
init:;
  I Qe = ival("1.602176634e-19"), HB = ival("1.054571817e-34"), Cl = ival("299792458"), KB = ival("1.380649e-23");
  KAP = divi(Qe, mul(HB, Cl));                       /* k0 = KAP * E[eV], 1/m */
  I kbev = divi(KB, Qe);
  KTH = mul(kbev, pt(800)); KTC = mul(kbev, pt(300));
  D_ = ival("150e-9"); T_ = ival("3e-6"); EC = sq(ival("3.51"));
  I af = divi(mul(mul(pt(4), PI_), sq(ival("12e-6"))), sq(ival("0.005")));   /* N pi r^2/a^2, N = 4 */
  PREF = mul(mul(Qe, divi(Qe, mul(mul(pt(4), sq(PI_)), HB))), sub(pt(1), af));
  if (argv[1][0] == 'p') {
    I E = { atof(argv[2]), atof(argv[3]) }, V = { atof(argv[4]), atof(argv[5]) };
    I f = density(E, V, atoi(argv[6])); printf("%.17g %.17g bad=%d\n", f.a, f.b, BAD); return 0;
  }
  int s = atoi(argv[1]), K = atoi(argv[2]); double tau_ev = atof(argv[3]), tau_pr = atof(argv[4]); DEADLINE = atof(argv[5]);
  t_start = now();
  /* slab s of K (K a power of two) covers E in [(s*EG)/K, ((s+1)*EG)/K]; with EG the binary64 number 0.36 and K a
     power of two these endpoints are nested exactly across K (scaling by 2^j commutes with rounding), so slabs of
     different K tile [0, EG] without gaps; ((K)*EG)/K == EG exactly.  EG = binary64(.36) as in the archive. */
  if (K <= 0 || (K & (K - 1))) { fprintf(stderr, "K must be a power of two\n"); return 2; }
  double EG = 0.36;
  double e0 = ((double)s * EG) / K, e1 = ((double)(s + 1) * EG) / K;
  double lev, hev, lpr, hpr;
  integrate(e0, e1, 0.0, XMAX, 1, tau_ev, &lev, &hev);
  long nev = NBOX;
  integrate(e0, e1, 0.0, 1.0, 0, tau_pr, &lpr, &hpr);
  double lo = dn(lev + lpr), hi = upp(hev + hpr);
  printf("{\"shard\": %d, \"nshards\": %d, \"E0\": %.17g, \"E1\": %.17g, \"ev\": [%.17g, %.17g], \"prop\": [%.17g, %.17g], "
         "\"lo\": %.17g, \"hi\": %.17g, \"boxes_ev\": %ld, \"boxes_prop\": %ld, \"maxdepth\": %d, \"failed\": %d, \"timeout\": %d, "
         "\"seconds\": %.1f, \"tau_ev\": %g, \"tau_prop\": %g}\n",
         s, K, e0, e1, lev, hev, lpr, hpr, lo, hi, nev, NBOX - nev, MAXDEPTH, FAILED, TIMEOUT, now() - t_start, tau_ev, tau_pr);
  return (FAILED || TIMEOUT) ? 1 : 0;
}
