/* A24: certified connectedness of the half-power set of the R19 12-cavity CMT front cascaded with the frozen 52-rail
 * core, for EVERY point of the 37-variable box (211):  |df_j| <= 0.001 MHz, |dt_j| <= 1e-5 t_j, |dkappa_{L,R}| <= 1e-5
 * kappa, Q_j in [40000, 65000].
 *
 * Model: S21 = f21 c21 / (1 - f22 c11), front by the continuant formula of r19_tolerance.front_vec, core = r19_design.core_s
 * = core_hermite(f, ones(24), esr = 0.02) (52-node nodal admittance, 24 vendor chips with the Hermite trims, two coaxial
 * stubs), with the binary64 constants of the author's code (core24.h, written by extract24.py + mkheader24.py).
 *
 * Proof (README.md): H = {f : |S21|^2 >= peak^2/2}.  Outside W = [f0 - 25.72, f0 + 26.11] MHz, |S21|^2 < 0.9441^2/2 for
 * any passive rear (Theorem I.A24); inside W the f-axis is covered by cells, each evaluated with ALL 37 parameters as
 * intervals, and labelled O (sup g < p0^2/2, p0 = certified lower bound of |S21(f0)|), IN (inf g >= THR_IN >= peak^2/2,
 * the latter because every cell has sup g <= 2 THR_IN), T+ (Re S21'/S21 > 0, g increasing) or T- (g decreasing).  The label sequence
 * [O|T+]* IN+ [O|T-]* forces H to be one interval.  The core and its f-derivative are enclosed by a verified
 * (preconditioned, Neumann-bounded) 52x52 complex interval solve.
 *
 * usage: a24c lo_offset_MHz hi_offset_MHz [initial_cell_MHz]   (offsets from f0; the full window is -25.72 26.11)
 * exit 0 iff every cell of [lo, hi] is labelled and the local pattern is consistent; prints the label runs (merge24.py
 * checks the global pattern over all shards).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { double a, b; } I;
static double dn(double x) { return nextafter(x, -INFINITY); }
static double up(double x) { return nextafter(x, INFINITY); }
static I mk(double a, double b) { I r = { dn(a), up(b) }; return r; }
static I pt(double x) { I r = { x, x }; return r; }
static I hull(double a, double b) { I r = { a, b }; return r; }
static I add(I x, I y) { return mk(x.a + y.a, x.b + y.b); }
static I sub(I x, I y) { return mk(x.a - y.b, x.b - y.a); }
static I neg(I x) { I r = { -x.b, -x.a }; return r; }
static I mul(I x, I y) { double p0 = x.a * y.a, p1 = x.a * y.b, p2 = x.b * y.a, p3 = x.b * y.b; return mk(fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3))); }
static int BAD;
static I divi(I x, I y) { if (y.a <= 0 && y.b >= 0) { BAD = 1; I r = { -INFINITY, INFINITY }; return r; } double p0 = x.a / y.a, p1 = x.a / y.b, p2 = x.b / y.a, p3 = x.b / y.b; return mk(fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3))); }
static I sq(I x) { if (x.a >= 0) return mk(x.a * x.a, x.b * x.b); if (x.b <= 0) return mk(x.b * x.b, x.a * x.a); I r = { 0, up(fmax(x.a * x.a, x.b * x.b)) }; return r; }
static I isqrt(I x) { return mk(sqrt(fmax(x.a, 0)), sqrt(fmax(x.b, 0))); }
static double mag(I x) { return fmax(fabs(x.a), fabs(x.b)); }
static double wl(double v) { return dn(v - 4 * 2.220446049250313e-16 * fabs(v) - 1e-300); }
static double wh(double v) { return up(v + 4 * 2.220446049250313e-16 * fabs(v) + 1e-300); }
static I iexp(I x) { return mk(wl(exp(x.a)), wh(exp(x.b))); }
static I PI_;
static I icos(I x) {
  if (x.b - x.a >= 6.3) { I r = { -1, 1 }; return r; }
  double lo = wl(fmin(cos(x.a), cos(x.b))), hi = wh(fmax(cos(x.a), cos(x.b)));
  double k0 = floor(x.a / PI_.b) - 1, k1 = ceil(x.b / PI_.a) + 1;
  for (double k = k0; k <= k1; k++) { I kp = mul(pt(k), PI_); if (kp.b >= x.a && kp.a <= x.b) { if (fmod(fabs(k), 2) == 0) hi = 1; else lo = -1; } }
  if (lo < -1) lo = -1; if (hi > 1) hi = 1; I r = { lo, hi }; return r;
}
static I isin(I x) { return icos(sub(x, mul(PI_, pt(0.5)))); }
static I ival(const char *s) { double v = strtod(s, NULL); return mk(v, v); }
/* complex intervals */
typedef struct { I re, im; } C;
static C cc(I re, I im) { C r = { re, im }; return r; }
static C cr(I x) { return cc(x, pt(0)); }
static C cadd(C x, C y) { return cc(add(x.re, y.re), add(x.im, y.im)); }
static C csub(C x, C y) { return cc(sub(x.re, y.re), sub(x.im, y.im)); }
static C cmul(C x, C y) { return cc(sub(mul(x.re, y.re), mul(x.im, y.im)), add(mul(x.re, y.im), mul(x.im, y.re))); }
static C cconj(C x) { return cc(x.re, neg(x.im)); }
static C cneg(C x) { return cc(neg(x.re), neg(x.im)); }
static I cabs2(C x) { return add(sq(x.re), sq(x.im)); }
static C cdiv(C x, C y) { I d = cabs2(y); C n = cmul(x, cconj(y)); return cc(divi(n.re, d), divi(n.im, d)); }
static C cexpi(I t) { return cc(icos(t), isin(t)); }
static double cmag(C x) { double a = mag(x.re), b = mag(x.im); return up(sqrt(up(up(a * a) + up(b * b)))); }
static C czero(void) { return cr(pt(0)); }
#include "core24.h"
#include <time.h>
static double nowt(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static I ilog(I x) { return mk(wl(log(x.a)), wh(log(x.b))); }
/* ---------- dual complex intervals (value, d/df) */
typedef struct { C v, d; } CD;
static CD dcon(C v) { CD r = { v, czero() }; return r; }
static CD dadd(CD x, CD y) { CD r = { cadd(x.v, y.v), cadd(x.d, y.d) }; return r; }
static CD dsub(CD x, CD y) { CD r = { csub(x.v, y.v), csub(x.d, y.d) }; return r; }
static CD dmul(CD x, CD y) { CD r = { cmul(x.v, y.v), cadd(cmul(x.v, y.d), cmul(x.d, y.v)) }; return r; }
static CD dinv(CD x) { C iv_ = cdiv(cr(pt(1)), x.v); CD r = { iv_, cneg(cmul(x.d, cmul(iv_, iv_))) }; return r; }
static CD ddiv(CD x, CD y) { return dmul(x, dinv(y)); }
static CD dscal(CD x, C s) { CD r = { cmul(x.v, s), cmul(x.d, s) }; return r; }
static int FAILX;
static C csqrt_(C z) {
  I x = z.re, y = z.im; I m = isqrt(add(sq(x), sq(y)));
  if (x.a > 0) { I re = isqrt(mul(add(m, x), pt(0.5))); return cc(re, divi(y, mul(pt(2), re))); }
  if (x.b < 0 && y.a > 0) { I im = isqrt(mul(sub(m, x), pt(0.5))); return cc(divi(y, mul(pt(2), im)), im); }
  FAILX = 1; return cc(hull(-INFINITY, INFINITY), hull(-INFINITY, INFINITY));
}
static CD dsqrt(CD z) { C s = csqrt_(z.v); CD r = { s, cdiv(z.d, cmul(cr(pt(2)), s)) }; return r; }
static C ctanh_(C u) {   /* tanh(p+iq) = (sinh 2p + i sin 2q)/(cosh 2p + cos 2q) */
  I p2 = mul(pt(2), u.re), q2 = mul(pt(2), u.im);
  I ep = iexp(p2), em = iexp(neg(p2));
  I sh = mul(sub(ep, em), pt(0.5)), ch = mul(add(ep, em), pt(0.5));
  I den = add(ch, icos(q2));
  return cc(divi(sh, den), divi(isin(q2), den));
}
static CD dtanh(CD u) { C t = ctanh_(u.v); CD r = { t, cmul(u.d, csub(cr(pt(1)), cmul(t, t))) }; return r; }
/* ---------- core */
#define NN 52
#define NB 26
static C Yv[NN][NN], Yd[NN][NN];
static double Rr[NN][NN], Ri[NN][NN];
static int finv52(void) {
  static double A[NN][2 * NN][2]; int n = NN;
  for (int i = 0; i < n; i++) for (int j = 0; j < 2 * n; j++) {
    if (j < n) { A[i][j][0] = 0.5 * (Yv[i][j].re.a + Yv[i][j].re.b); A[i][j][1] = 0.5 * (Yv[i][j].im.a + Yv[i][j].im.b); }
    else { A[i][j][0] = (j - n == i); A[i][j][1] = 0; } }
  for (int col = 0; col < n; col++) {
    int p = col; double best = 0;
    for (int r = col; r < n; r++) { double v = hypot(A[r][col][0], A[r][col][1]); if (v > best) { best = v; p = r; } }
    if (best == 0) return 0;
    if (p != col) for (int j = 0; j < 2 * n; j++) for (int c = 0; c < 2; c++) { double t0 = A[col][j][c]; A[col][j][c] = A[p][j][c]; A[p][j][c] = t0; }
    double pr = A[col][col][0], pi = A[col][col][1], d = pr * pr + pi * pi, ir = pr / d, ii = -pi / d;
    for (int j = 0; j < 2 * n; j++) { double x0 = A[col][j][0], x1 = A[col][j][1]; A[col][j][0] = x0 * ir - x1 * ii; A[col][j][1] = x0 * ii + x1 * ir; }
    for (int r = 0; r < n; r++) if (r != col) { double fr = A[r][col][0], fi = A[r][col][1]; if (fr == 0 && fi == 0) continue;
      for (int j = 0; j < 2 * n; j++) { double x0 = A[col][j][0], x1 = A[col][j][1]; A[r][j][0] -= fr * x0 - fi * x1; A[r][j][1] -= fr * x1 + fi * x0; } }
  }
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { Rr[i][j] = A[i][j + n][0]; Ri[i][j] = A[i][j + n][1]; }
  return 1;
}
static C rp(int i, int j) { return cc(pt(Rr[i][j]), pt(Ri[i][j])); }
static double E_INF;
/* (I+E)^{-1} v with E = R Yv - I: enclosure v + ball(erow_i ||v||/(1-e)) */
static double erow[NN];
static void prec_setup(void) {
  static C E[NN][NN]; double e = 0;
  for (int i = 0; i < NN; i++) { double s = 0;
    for (int j = 0; j < NN; j++) { C t = czero(); for (int k = 0; k < NN; k++) t = cadd(t, cmul(rp(i, k), Yv[k][j])); if (i == j) t = csub(t, cr(pt(1))); E[i][j] = t; s = up(s + cmag(t)); }
    erow[i] = s; if (s > e) e = s; }
  E_INF = e;
}
static void neumann(C *v) {   /* in place: v <- enclosure of (I+E)^{-1} v */
  double nv = 0; for (int i = 0; i < NN; i++) { double m = cmag(v[i]); if (m > nv) nv = m; }
  double tot = up(nv / dn(1 - E_INF));
  for (int i = 0; i < NN; i++) { double r = up(erow[i] * tot); v[i] = cadd(v[i], cc(hull(-r, r), hull(-r, r))); }
}
typedef struct { CD c11, c21; int fail; } Core;
static I TWO_PI;
static Core core(I F) {      /* F in Hz */
  Core out; out.fail = 0; FAILX = 0; BAD = 0;
  CD f = { cr(F), cr(pt(1)) };
  CD w = dscal(f, cr(TWO_PI));
  /* manufacturer_Z: R2 + zm za/(zm + za), zm = K sqrt(f) + i w L, za = R1 + 1/(i w C1) */
  I sf = isqrt(F); CD sqf = { cr(sf), cr(divi(pt(1), mul(pt(2), sf))) };
  CD zm = dadd(dscal(sqf, cr(pt(C_K))), dscal(w, cc(pt(0), pt(C_L))));
  CD za = dadd(dcon(cr(pt(C_R1))), dinv(dscal(w, cc(pt(0), pt(C_C1)))));
  CD Zm = dadd(dcon(cr(pt(C_R2))), ddiv(dmul(zm, za), dadd(zm, za)));
  /* chips: + esr 0.02 + i (w L - 1/(w C)) */
  CD react = dsub(dscal(w, cr(pt(C_chipL))), dinv(dscal(w, cr(pt(C_chipC)))));
  CD zchip = dadd(dadd(Zm, dcon(cr(ival("0.02")))), dscal(react, cc(pt(0), pt(1))));
  /* coax stub: R' = rs/(2 pi) (1/a + 1/b), rs = sqrt(w mu0/(2 sigma)); L' = mu0/(2pi) ln(b/a); C' = 2 pi eps0/ln(b/a);
     gamma = sqrt((R' + i w L')(i w C')), zc = sqrt((R' + i w L')/(i w C')), z = zc tanh(gamma ell) */
  I lnba = ilog(divi(pt(C_b), pt(C_a)));
  I rsv = isqrt(divi(mul(w.v.re, pt(C_MU0)), mul(pt(2), pt(C_SIGMA))));
  CD rs = { cr(rsv), cr(divi(mul(pt(C_MU0), TWO_PI), mul(mul(pt(4), pt(C_SIGMA)), rsv))) };    /* d/df sqrt(2 pi f mu0/(2 sigma)) */
  I k1 = mul(divi(pt(1), TWO_PI), add(divi(pt(1), pt(C_a)), divi(pt(1), pt(C_b))));
  CD Rp = dscal(rs, cr(k1));
  I Lp = mul(divi(pt(C_MU0), TWO_PI), lnba), Cp = divi(mul(TWO_PI, pt(C_EPS0)), lnba);
  CD ser = dadd(Rp, dscal(w, cc(pt(0), Lp)));
  CD sh = dscal(w, cc(pt(0), Cp));
  CD gam = dsqrt(dmul(ser, sh)), zc = dsqrt(ddiv(ser, sh));
  CD zst = dmul(zc, dtanh(dscal(gam, cr(pt(C_ell)))));
  CD y[NB];
  for (int j = 0; j < NB; j++) y[j] = dinv((j == STUB0 || j == STUB1) ? zst : zchip);
  if (FAILX || BAD) { out.fail = 1; return out; }
  /* Yi = w LIN + B diag(y) B^T,  Yi' = 2 pi LIN + B diag(y') B^T */
  for (int i = 0; i < NN; i++) for (int j = 0; j < NN; j++) {
    C L = cc(pt(LINre[i * NN + j]), pt(LINim[i * NN + j]));
    C v = cmul(w.v, L), d = cmul(cr(TWO_PI), L);
    for (int k = 0; k < NB; k++) { double bb = Bm[i * NB + k] * Bm[j * NB + k]; if (bb != 0) { v = cadd(v, cmul(cr(pt(bb)), y[k].v)); d = cadd(d, cmul(cr(pt(bb)), y[k].d)); } }
    Yv[i][j] = v; Yd[i][j] = d;
  }
  if (!finv52()) { out.fail = 2; return out; }
  prec_setup();
  if (!(E_INF < 0.9)) { out.fail = 3; return out; }
  /* X = Yi^{-1} TAP (2 columns): x~ = R TAP, X = x~ + (I+E)^{-1} R (TAP - Yi x~) */
  C X[2][NN], Xd[2][NN];
  for (int c = 0; c < 2; c++) {
    C xt[NN], r[NN], v[NN];
    for (int i = 0; i < NN; i++) { double sr = 0, si = 0; for (int k = 0; k < NN; k++) { sr += Rr[i][k] * TAPm[k * 2 + c]; si += Ri[i][k] * TAPm[k * 2 + c]; } xt[i] = cc(pt(sr), pt(si)); }
    for (int i = 0; i < NN; i++) { C s = cr(pt(TAPm[i * 2 + c])); for (int k = 0; k < NN; k++) s = csub(s, cmul(Yv[i][k], xt[k])); r[i] = s; }
    for (int i = 0; i < NN; i++) { C s = czero(); for (int k = 0; k < NN; k++) s = cadd(s, cmul(rp(i, k), r[k])); v[i] = s; }
    neumann(v);
    for (int i = 0; i < NN; i++) X[c][i] = cadd(xt[i], v[i]);
    /* X' = -Yi^{-1} (Yi' X) */
    C b[NN]; for (int i = 0; i < NN; i++) { C s = czero(); for (int k = 0; k < NN; k++) s = cadd(s, cmul(Yd[i][k], X[c][k])); b[i] = cneg(s); }
    for (int i = 0; i < NN; i++) { C s = czero(); for (int k = 0; k < NN; k++) s = cadd(s, cmul(rp(i, k), b[k])); v[i] = s; }
    neumann(v);
    for (int i = 0; i < NN; i++) Xd[c][i] = v[i];
  }
  /* yp = i w diag(CP) + w^2 TAP^T X ; derivative */
  CD yp[2][2];
  for (int a = 0; a < 2; a++) for (int c = 0; c < 2; c++) {
    C s = czero(), sd = czero();
    for (int k = 0; k < NN; k++) { s = cadd(s, cmul(cr(pt(TAPm[k * 2 + a])), X[c][k])); sd = cadd(sd, cmul(cr(pt(TAPm[k * 2 + a])), Xd[c][k])); }
    CD ts = { s, sd };
    CD w2 = dmul(w, w);
    CD v = dmul(w2, ts);
    if (a == c) v = dadd(v, dscal(w, cc(pt(0), pt(CPv[a]))));
    yp[a][c] = dscal(v, cr(pt(50)));      /* A = 50 yp */
  }
  /* S = (I + A)^{-1} (I - A), 2x2: (I+A)^{-1} = adj/det */
  CD one = dcon(cr(pt(1)));
  CD p11 = dadd(one, yp[0][0]), p12 = yp[0][1], p21 = yp[1][0], p22 = dadd(one, yp[1][1]);
  CD det = dsub(dmul(p11, p22), dmul(p12, p21)); CD idet = dinv(det);
  CD i11 = dmul(p22, idet), i12 = dscal(dmul(p12, idet), cr(pt(-1))), i21 = dscal(dmul(p21, idet), cr(pt(-1))), i22 = dmul(p11, idet);
  CD m11 = dsub(one, yp[0][0]), m12 = dscal(yp[0][1], cr(pt(-1))), m21 = dscal(yp[1][0], cr(pt(-1))), m22 = dsub(one, yp[1][1]);
  out.c11 = dadd(dmul(i11, m11), dmul(i12, m21));
  out.c21 = dadd(dmul(i21, m11), dmul(i22, m21));
  if (FAILX || BAD) out.fail = 4;
  return out;
}
/* ---------- front over the whole 37-box */
static const char *FRs[12] = { "495.109018808047", "495.118018808047", "495.146018808047", "495.201018808047", "495.219018808047", "495.200018808047",
  "495.217018808047", "495.270018808047", "495.286018808047", "495.266018808047", "495.271018808047", "495.296018808047" };
static const char *TRs[11] = { "30.348317288941", "14.052703605420", "9.759922955198", "7.922500592023", "7.086981915438", "6.841238236793",
  "7.086981915438", "7.922500592023", "9.759922955198", "14.052703605420", "30.348317288941" };
static I FS[12], GAM[12], TT2[11], TT1[11], TPROD, KL, KR;
static void front_setup(void) {
  I M6 = ival("1e6"), dF = ival("1000"), rel = ival("0.00001");
  for (int j = 0; j < 12; j++) {
    I c = mul(ival(FRs[j]), M6); FS[j] = hull(sub(c, dF).a, add(c, dF).b);
    /* gamma_j = pi fs_j / Q_j, Q_j in [40000, 65000] */
    I g1 = divi(mul(PI_, FS[j]), ival("65000")), g2 = divi(mul(PI_, FS[j]), ival("40000"));
    GAM[j] = hull(g1.a, g2.b);
  }
  TPROD = pt(1);
  for (int j = 0; j < 11; j++) {
    I c = mul(mul(ival(TRs[j]), TWO_PI), M6); I r = mul(pt(mag(c)), rel); I t = hull(sub(c, r).a, add(c, r).b);
    TT2[j] = sq(t); TT1[j] = t; TPROD = mul(TPROD, t);
  }
  I k = mul(mul(ival("103.928726946503"), TWO_PI), M6); I r = mul(k, rel);
  KL = hull(sub(k, r).a, add(k, r).b); KR = KL;
}
typedef struct { I g, lg; int fail; } Eval;   /* g = |S21|^2 enclosure, lg = Re(S21'/S21) enclosure (1/Hz) */
static Eval evaluate(I F) {
  Eval ev = { {0, 0}, {0, 0}, 0 };
  Core co = core(F);
  if (co.fail) { ev.fail = 10 + co.fail; return ev; }
  BAD = 0;
  /* Front by the resolvent perturbation identity of Theorem 55, on the whole cell x 37-box:
     A = diag(a_j) - i T (tridiagonal), a_j = gamma_j + i 2 pi (f - fs_j) (+ kappa/2 at the ends); A0 = a point matrix
     (doubles at the box centre), E = A - A0 with |E| <= Eabs entrywise; B >= |A0^{-1}| (verified); M = B Eabs,
     |A^{-1} - A0^{-1}| <= (I - M)^{-1} M B.  Then S21_front = -sqrt(kL kR) [A^{-1}]_{11,0}, S22_front = 1 - kR [A^{-1}]_{11,11},
     and d/df A^{-1} = -2 pi i A^{-2}. */
  enum { n = 12 };
  C Ai[n]; I tt[11];
  for (int j = 0; j < n; j++) { C x = cc(GAM[j], mul(TWO_PI, sub(F, FS[j]))); if (j == 0) x = cadd(x, cr(mul(KL, pt(0.5)))); if (j == n - 1) x = cadd(x, cr(mul(KR, pt(0.5)))); Ai[j] = x; }
  for (int j = 0; j < 11; j++) tt[j] = TT1[j];
  double a0r[n], a0i[n], t0[11];
  for (int j = 0; j < n; j++) { a0r[j] = 0.5 * (Ai[j].re.a + Ai[j].re.b); a0i[j] = 0.5 * (Ai[j].im.a + Ai[j].im.b); }
  for (int j = 0; j < 11; j++) t0[j] = 0.5 * (tt[j].a + tt[j].b);
  /* float inverse of A0 */
  static double G[n][2 * n][2];
  for (int i = 0; i < n; i++) for (int j = 0; j < 2 * n; j++) { G[i][j][0] = 0; G[i][j][1] = 0; }
  for (int i = 0; i < n; i++) { G[i][i][0] = a0r[i]; G[i][i][1] = a0i[i]; G[i][n + i][0] = 1; }
  for (int i = 0; i < 11; i++) { G[i][i + 1][1] = -t0[i]; G[i + 1][i][1] = -t0[i]; }
  for (int col = 0; col < n; col++) {
    int p = col; double best = 0;
    for (int r = col; r < n; r++) { double v = hypot(G[r][col][0], G[r][col][1]); if (v > best) { best = v; p = r; } }
    if (p != col) for (int j = 0; j < 2 * n; j++) for (int c = 0; c < 2; c++) { double q = G[col][j][c]; G[col][j][c] = G[p][j][c]; G[p][j][c] = q; }
    double pr = G[col][col][0], pi = G[col][col][1], d = pr * pr + pi * pi, ir = pr / d, ii = -pi / d;
    for (int j = 0; j < 2 * n; j++) { double x0 = G[col][j][0], x1 = G[col][j][1]; G[col][j][0] = x0 * ir - x1 * ii; G[col][j][1] = x0 * ii + x1 * ir; }
    for (int r = 0; r < n; r++) if (r != col) { double fr = G[r][col][0], fi = G[r][col][1]; if (fr == 0 && fi == 0) continue;
      for (int j = 0; j < 2 * n; j++) { double x0 = G[col][j][0], x1 = G[col][j][1]; G[r][j][0] -= fr * x0 - fi * x1; G[r][j][1] -= fr * x1 + fi * x0; } }
  }
  /* verified enclosure of A0^{-1}: E0 = R A0 - I, |A0^{-1} - R| <= erow_i ||R||_inf/(1 - e0) */
  C A0[n][n]; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A0[i][j] = czero();
  for (int i = 0; i < n; i++) A0[i][i] = cc(pt(a0r[i]), pt(a0i[i]));
  for (int i = 0; i < 11; i++) { A0[i][i + 1] = cc(pt(0), pt(-t0[i])); A0[i + 1][i] = cc(pt(0), pt(-t0[i])); }
  double er[n], e0 = 0, rinf = 0;
  for (int i = 0; i < n; i++) { double s_ = 0, rs_ = 0;
    for (int j = 0; j < n; j++) { C x = czero(); for (int k = 0; k < n; k++) x = cadd(x, cmul(cc(pt(G[i][n + k][0]), pt(G[i][n + k][1])), A0[k][j])); if (i == j) x = csub(x, cr(pt(1))); s_ = up(s_ + cmag(x)); rs_ = up(rs_ + cmag(cc(pt(G[i][n + j][0]), pt(G[i][n + j][1])))); }
    er[i] = s_; if (s_ > e0) e0 = s_; if (rs_ > rinf) rinf = rs_; }
  if (!(e0 < 0.5)) { ev.fail = 30; return ev; }
  C X0[n][n]; double Bm_[n][n];
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double rr = up(er[i] * up(rinf / dn(1 - e0))); X0[i][j] = cadd(cc(pt(G[i][n + j][0]), pt(G[i][n + j][1])), cc(hull(-rr, rr), hull(-rr, rr))); Bm_[i][j] = cmag(X0[i][j]); }
  /* Eabs */
  double Ea[n][n]; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Ea[i][j] = 0;
  for (int j = 0; j < n; j++) Ea[j][j] = cmag(csub(Ai[j], A0[j][j]));
  for (int j = 0; j < 11; j++) { double m = mag(sub(tt[j], pt(t0[j]))); Ea[j][j + 1] = m; Ea[j + 1][j] = m; }
  /* M = B Eabs (upward), Delta <= sum_{k=1}^{6} M^k B + ||M||^7 ||B|| / (1 - ||M||) */
  double Mm[n][n], mn = 0, bn = 0;
  for (int i = 0; i < n; i++) { double rs_ = 0, bs = 0; for (int j = 0; j < n; j++) { double s_ = 0; for (int k = 0; k < n; k++) s_ = up(s_ + up(Bm_[i][k] * Ea[k][j])); Mm[i][j] = s_; rs_ = up(rs_ + s_); bs = up(bs + Bm_[i][j]); } if (rs_ > mn) mn = rs_; if (bs > bn) bn = bs; }
  if (!(mn < 0.5)) { ev.fail = 31; return ev; }
  double T[n][n], Dl[n][n];
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { T[i][j] = Bm_[i][j]; Dl[i][j] = 0; }
  for (int k = 0; k < 6; k++) {
    double U[n][n];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double s_ = 0; for (int l = 0; l < n; l++) s_ = up(s_ + up(Mm[i][l] * T[l][j])); U[i][j] = s_; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { T[i][j] = U[i][j]; Dl[i][j] = up(Dl[i][j] + U[i][j]); }
  }
  double tailb = up(up(pow(mn, 7) * (1 + 1e-12)) * up(bn / dn(1 - mn)));
  C Xi[n][n];
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double rr = up(Dl[i][j] + tailb); Xi[i][j] = cadd(X0[i][j], cc(hull(-rr, rr), hull(-rr, rr))); }
  /* A^{-2} entries needed: (11,0) and (11,11) */
  C s2_10 = czero(), s2_11 = czero();
  for (int k = 0; k < n; k++) { s2_10 = cadd(s2_10, cmul(Xi[11][k], Xi[k][0])); s2_11 = cadd(s2_11, cmul(Xi[11][k], Xi[k][11])); }
  C m2pii = cc(pt(0), neg(TWO_PI));               /* -2 pi i */
  I skk = isqrt(mul(KL, KR));
  CD f21 = { cmul(cr(neg(skk)), Xi[11][0]), cmul(cr(neg(skk)), cmul(m2pii, s2_10)) };
  CD f22 = { csub(cr(pt(1)), cmul(cr(KR), Xi[11][11])), cneg(cmul(cr(KR), cmul(m2pii, s2_11))) };
  CD den = dsub(dcon(cr(pt(1))), dmul(f22, co.c11));
  CD S = ddiv(dmul(f21, co.c21), den);
  ev.g = cabs2(S.v);
  /* S'/S = f21'/f21 + c21'/c21 - den'/den */
  C r1 = cdiv(f21.d, f21.v), r2 = cdiv(co.c21.d, co.c21.v), r3 = cdiv(den.d, den.v);
  C rr = csub(cadd(r1, r2), r3);
  ev.lg = rr.re;
  if (BAD || FAILX) ev.fail = 20;
  return ev;
}
/* ---------- driver */
typedef struct { double lo, hi; char lab; double gsup, ginf; } Cell;
static Cell *cells; static int ncell, ccell;
static double P0SQ_HALF, THR_IN = 0.455;   /* IN: inf g >= THR_IN; every cell must have sup g <= 2 THR_IN (so peak^2/2 <= THR_IN) */      /* p0^2 / 2 (lower bound of peak^2/2) */
static int classify(double lo, double hi, Cell *out) {
  I F = hull(lo, hi);
  Eval e = evaluate(F);
  out->lo = lo; out->hi = hi; out->lab = '?'; out->gsup = e.g.b; out->ginf = e.g.a;
  if (e.fail) return 0;
  if (e.g.b > 2 * THR_IN) return 0;
  if (e.g.b < P0SQ_HALF) { out->lab = 'O'; return 1; }
  if (e.g.a >= THR_IN) { out->lab = 'I'; return 1; }
  if (e.lg.a > 0) { out->lab = '+'; return 1; }
  if (e.lg.b < 0) { out->lab = '-'; return 1; }
  return 0;
}
int main(int argc, char **argv) {
  PI_ = hull(3.141592653589793, 3.1415926535897936); TWO_PI = mul(pt(2), PI_);
  front_setup();
  if (getenv("THR_IN")) THR_IN = atof(getenv("THR_IN"));
  if (argc >= 2 && !strcmp(argv[1], "check")) {      /* floating cross-check of the core against the author's core_s */
    double worst = 0;
    for (int k = 0; k < NREF; k++) {
      Core c = core(pt(REFS[k][0]));
      double e1 = fabs(0.5 * (c.c11.v.re.a + c.c11.v.re.b) - REFS[k][1]) + fabs(0.5 * (c.c11.v.im.a + c.c11.v.im.b) - REFS[k][2]);
      double e2 = fabs(0.5 * (c.c21.v.re.a + c.c21.v.re.b) - REFS[k][3]) + fabs(0.5 * (c.c21.v.im.a + c.c21.v.im.b) - REFS[k][4]);
      int in1 = c.c21.v.re.a <= REFS[k][3] && REFS[k][3] <= c.c21.v.re.b;
      printf("f=%.6f MHz fail=%d |dS11|=%.2e |dS21|=%.2e width(S21re)=%.2e ref-inside=%d\n", REFS[k][0] / 1e6, c.fail, e1, e2, c.c21.v.re.b - c.c21.v.re.a, in1);
      if (e1 + e2 > worst) worst = e1 + e2;
    }
    printf("max deviation %.3e\n", worst); return worst < 1e-9 ? 0 : 1;
  }
  if (argc >= 4 && !strcmp(argv[1], "scan")) {   /* diagnostics: g and Re S'/S at points (37-box intervals) */
    double a0 = atof(argv[2]), a1 = atof(argv[3]); int m = argc > 4 ? atoi(argv[4]) : 30;
    for (int k = 0; k <= m; k++) { double off = a0 + (a1 - a0) * k / m; I F = pt(494948328.88377345 + off * 1e6); Eval e = evaluate(F);
      printf("%9.4f g=[%.5f,%.5f] lg=[%.3e,%.3e] fail=%d\n", off, e.g.a, e.g.b, e.lg.a, e.lg.b, e.fail); }
    return 0; }
  if (argc < 3) { fprintf(stderr, "usage: %s lo_offset_MHz hi_offset_MHz [cell_MHz]\n", argv[0]); return 2; }
  /* f0 (Hz) = 494948328.88377345 exactly; enclosure */
  I F0e = ival("494948328.88377345");
  /* p0: lower bound of |S21(f0)| over the 37-box */
  Eval e0 = evaluate(F0e);
  if (e0.fail) { printf("f0 evaluation failed\n"); return 1; }
  I p0sq = e0.g; P0SQ_HALF = dn(p0sq.a * 0.5);
  int p0ok = sqrt(p0sq.a) * (1 - 1e-15) > 0.9441;
  I lo = add(F0e, mul(ival(argv[1]), ival("1e6"))), hi = add(F0e, mul(ival(argv[2]), ival("1e6")));
  double a = lo.a, b = hi.b;      /* outward */
  double cw = argc > 3 ? atof(argv[3]) * 1e6 : 0.25e6;
  int n0 = (int)ceil((b - a) / cw);
  ccell = 1024; cells = malloc(sizeof(Cell) * ccell);
  int fails = 0; double gmax = 0, inmin = INFINITY;
  /* depth-first in increasing f, cells refined by bisection */
  typedef struct { double lo, hi; int d; } St; St *st = malloc(sizeof(St) * 4096); int sp = 0;
  for (int k = n0 - 1; k >= 0; k--) { double x0 = a + (b - a) * k / n0, x1 = (k == n0 - 1) ? b : a + (b - a) * (k + 1) / n0; if (k == 0) x0 = a; st[sp++] = (St){ x0, x1, 0 }; }
  /* consecutive cells share their endpoint exactly (same double), so the cells cover [a, b] */
  double t0 = nowt(), DL = getenv("DEADLINE") ? atof(getenv("DEADLINE")) : 1e9; int timedout = 0;
  while (sp) {
    if (nowt() - t0 > DL) { timedout = 1; fails += sp; break; }
    St s = st[--sp]; Cell c;
    int ok = classify(s.lo, s.hi, &c);
    if (!ok) {
      if (s.d >= 40 || s.hi - s.lo < 1.0) { fails++; c.lab = '?'; printf("UNRESOLVED cell [%.6f, %.6f] MHz offset g=[%.6g, %.6g]\n", (s.lo - 494948328.88377345) / 1e6, (s.hi - 494948328.88377345) / 1e6, c.ginf, c.gsup); }
      else { double m = 0.5 * (s.lo + s.hi); st[sp++] = (St){ m, s.hi, s.d + 1 }; st[sp++] = (St){ s.lo, m, s.d + 1 }; continue; }
    }
    if (ncell == ccell) { ccell *= 2; cells = realloc(cells, sizeof(Cell) * ccell); }
    if (c.gsup > gmax) gmax = c.gsup;
    if (c.lab == 'I' && c.ginf < inmin) inmin = c.ginf;
    cells[ncell++] = c;
  }
  /* run-length summary of labels */
  printf("{\"lo_offset\": \"%s\", \"hi_offset\": \"%s\", \"cells\": %d, \"unresolved\": %d, \"timeout\": %d, \"p0_lower\": %.10f, \"p0_gt_0.9441\": %s, \"max_g_upper\": %.10f, \"min_g_lower_IN\": %.10f, \"p0sq_half\": %.17g, \"thr_in\": %.17g, \"runs\": [",
         argv[1], argv[2], ncell, fails, timedout, sqrt(p0sq.a), p0ok ? "true" : "false", gmax, isfinite(inmin) ? inmin : 1e300, P0SQ_HALF, THR_IN);
  for (int i = 0; i < ncell; ) { int j = i; while (j < ncell && cells[j].lab == cells[i].lab) j++;
    printf("%s[\"%c\", %.17g, %.17g, %d]", i ? ", " : "", cells[i].lab, cells[i].lo, cells[j - 1].hi, j - i); i = j; }
  printf("]}\n");
  return (fails || !p0ok) ? 1 : 0;
}
