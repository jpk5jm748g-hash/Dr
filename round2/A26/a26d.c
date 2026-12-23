/* A26: interval certificate of the uniform phase-derivative bounds (255) of the R16 real-LC Floquet circulator model:
 *     sup_{f,p,delta} sum_{j=1..6} |d S_rv / d delta_j| < 0.83843509,   sup sum_j |d S_fw / d delta_j| < 0.97695177,
 * f in [1705,1795] MHz, p in the R16 nine-variable box (8 entries relative +-1e-5, psi +-1e-5 rad), six independent pump
 * phase errors |delta_j| <= 0.1 deg.  Model: the authors' 3x3 Kirchhoff-Floquet chain (src/r16_joint_15d_interval.py),
 * signed harmonics n in Z, S = c1 I + c2 [Q^{-1}]_{00}; checked against a float model with N = 8 (sampled max 0.68139505
 * = the manuscript's value).
 *
 * Exact derivative of the infinite chain: d_j S = -c2 sum_k ( Y_k dV_k X_{k+1} + Y_{k+1} dV_k^H X_k ),
 *   X_k = [Q^{-1}]_{k,0}, Y_k = [Q^{-1}]_{0,k}, V_k = coupling block (k -> k+1), dV_k = d V_k / d delta_j.
 * Retained harmonics |n| <= N.  Infinite tails: the exact left/right Schur complements of the tails satisfy
 *   ||L_m||_2 <= 1/(C_low v_m^2 - K_up),  v_m = min |f + m Omega|  (|m| > N),
 * with C_low = 0.66 (Theorem r17positive: C(t) >= 0.66447 I for phase errors <= 0.6 deg) and K_up = 8e6 + 6 f0 mL_max r
 * (the 9-box tail constant of r16_interval_9box.py plus the Weyl bound of the phase perturbation of K).  The retained
 * end pivots get the perturbation V^H L V with an interval matrix of entries bounded by ||V||_F^2 / (C v^2 - K), and the
 * tail links are summed by a geometric majorant (see README.md).
 *
 * Arithmetic: binary64 intervals, each + - * / sqrt rounded outward by nextafter; cos/sin/exp from libm widened by
 * 4 ulp + 1e-300; 3x3 inverses by a float preconditioner C and the Neumann enclosure (C A)^{-1} = I - E + R,
 * |R_ij| <= e^2/(1-e), e = ||E||_inf < 1.
 *
 * usage: a26d f_lo f_hi nf [nsplit_phase] [N]   (f boxes of width (f_hi-f_lo)/nf, exact decimals given as strings)
 * prints per-box upper bounds and the maxima; exit 0 iff both targets hold on every box.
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
/* 3x3 complex interval matrices */
typedef struct { C e[3][3]; } M;
static M mzero(void) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = czero(); return r; }
static M mmul(M A, M B) { M r = mzero(); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) r.e[i][j] = cadd(r.e[i][j], cmul(A.e[i][k], B.e[k][j])); return r; }
static M madd(M A, M B) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = cadd(A.e[i][j], B.e[i][j]); return r; }
static M msub(M A, M B) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = csub(A.e[i][j], B.e[i][j]); return r; }
static M mneg(M A) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = cneg(A.e[i][j]); return r; }
static M mH(M A) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = cconj(A.e[j][i]); return r; }
static double mfro(M A) { double s = 0; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { double m = cmag(A.e[i][j]); s = up(s + up(m * m)); } return up(sqrt(s)); }
static double mrow2(M A) { /* ||A||_2 <= sqrt(||A||_1 ||A||_inf) */
  double r = 0, c = 0; for (int i = 0; i < 3; i++) { double s = 0, t = 0; for (int j = 0; j < 3; j++) { s = up(s + cmag(A.e[i][j])); t = up(t + cmag(A.e[j][i])); } if (s > r) r = s; if (t > c) c = t; }
  return up(sqrt(up(r * c))); }
static M mball(double rad) { M r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r.e[i][j] = cc(hull(-rad, rad), hull(-rad, rad)); return r; }
static int INVFAIL;
/* float complex 3x3 inverse of the midpoint (preconditioner only; not part of the rigour) */
static void finv(double ar[3][3], double ai[3][3], double cr_[3][3], double ci[3][3]) {
  /* Gauss-Jordan with partial pivoting on complex doubles */
  double m[3][6][2];
  for (int i = 0; i < 3; i++) for (int j = 0; j < 6; j++) { m[i][j][0] = j < 3 ? ar[i][j] : (j - 3 == i); m[i][j][1] = j < 3 ? ai[i][j] : 0; }
  for (int col = 0; col < 3; col++) {
    int p = col; double best = 0;
    for (int r = col; r < 3; r++) { double v = hypot(m[r][col][0], m[r][col][1]); if (v > best) { best = v; p = r; } }
    for (int j = 0; j < 6; j++) { double t0 = m[col][j][0], t1 = m[col][j][1]; m[col][j][0] = m[p][j][0]; m[col][j][1] = m[p][j][1]; m[p][j][0] = t0; m[p][j][1] = t1; }
    double pr = m[col][col][0], pi = m[col][col][1], d = pr * pr + pi * pi; double ir = pr / d, ii = -pi / d;
    for (int j = 0; j < 6; j++) { double x0 = m[col][j][0], x1 = m[col][j][1]; m[col][j][0] = x0 * ir - x1 * ii; m[col][j][1] = x0 * ii + x1 * ir; }
    for (int r = 0; r < 3; r++) if (r != col) { double fr = m[r][col][0], fi = m[r][col][1];
      for (int j = 0; j < 6; j++) { double x0 = m[col][j][0], x1 = m[col][j][1]; m[r][j][0] -= fr * x0 - fi * x1; m[r][j][1] -= fr * x1 + fi * x0; } }
  }
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { cr_[i][j] = m[i][j + 3][0]; ci[i][j] = m[i][j + 3][1]; }
}
static M minv(M A) {
  double ar[3][3], ai[3][3], cr_[3][3], ci[3][3];
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { ar[i][j] = 0.5 * (A.e[i][j].re.a + A.e[i][j].re.b); ai[i][j] = 0.5 * (A.e[i][j].im.a + A.e[i][j].im.b); }
  finv(ar, ai, cr_, ci);
  M Cm; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) Cm.e[i][j] = cc(pt(cr_[i][j]), pt(ci[i][j]));
  M B = mmul(Cm, A);               /* = I + E */
  M E = B; for (int i = 0; i < 3; i++) E.e[i][i] = csub(E.e[i][i], cr(pt(1)));
  double e = 0; for (int i = 0; i < 3; i++) { double s = 0; for (int j = 0; j < 3; j++) s = up(s + cmag(E.e[i][j])); if (s > e) e = s; }
  if (getenv("DBG")) fprintf(stderr, "minv e=%g\n", e);
  if (!(e < 0.5)) { INVFAIL = 1; return mball(INFINITY); }
  double rr = up(up(e * e) / dn(1 - e));            /* ||sum_{k>=2} (-E)^k||_inf <= e^2/(1-e), entries too */
  M Ninv = mneg(E); for (int i = 0; i < 3; i++) Ninv.e[i][i] = cadd(Ninv.e[i][i], cr(pt(1)));
  Ninv = madd(Ninv, mball(rr));
  return mmul(Ninv, Cm);
}
/* ---------------------------------------------------------------- model */
static I P[9], F0, H, GM, DE, CLOW, KUP, RAD;
static int N = 10;
#define MAXN 16
#define MAXD (3 * (2 * MAXN + 1))
typedef struct { double rv, fw; double tail; double e; int fail; } Res;
static C Q[MAXD][MAXD];
static double Rr[MAXD][MAXD], Ri[MAXD][MAXD];
/* float inverse (complex Gauss-Jordan, partial pivoting) of the midpoint of Q: preconditioner only */
static int finvn(int n) {
  static double A[MAXD][2 * MAXD][2];
  for (int i = 0; i < n; i++) for (int j = 0; j < 2 * n; j++) {
    if (j < n) { A[i][j][0] = 0.5 * (Q[i][j].re.a + Q[i][j].re.b); A[i][j][1] = 0.5 * (Q[i][j].im.a + Q[i][j].im.b); }
    else { A[i][j][0] = (j - n == i); A[i][j][1] = 0; }
  }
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
/* verified solve: columns cols[] of Q^{-1} (X: n x m) and rows of Q^{-1} (Y: m x n), componentwise enclosures */
static int vsolve(int n, const int *cols, int m, C X[][9], C Y[][MAXD], double *eout) {
  static C E[MAXD][MAXD], F[MAXD][MAXD];
  /* E = R Q - I, F = Q R - I */
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
    C s1 = czero(), s2 = czero();
    for (int k = 0; k < n; k++) { s1 = cadd(s1, cmul(rp(i, k), Q[k][j])); s2 = cadd(s2, cmul(Q[i][k], rp(k, j))); }
    if (i == j) { s1 = csub(s1, cr(pt(1))); s2 = csub(s2, cr(pt(1))); }
    E[i][j] = s1; F[i][j] = s2;
  }
  double e = 0, f = 0, erow[MAXD], fcol[MAXD];
  for (int i = 0; i < n; i++) { double s = 0, t = 0; for (int j = 0; j < n; j++) { s = up(s + cmag(E[i][j])); t = up(t + cmag(F[j][i])); } erow[i] = s; fcol[i] = t; if (s > e) e = s; if (t > f) f = t; }
  *eout = fmax(e, f);
  if (!(e < 0.9) || !(f < 0.9)) return 0;
  for (int c = 0; c < m; c++) {
    int col = cols[c];
    /* x~ = R e_col (point), d = R (e_col - Q x~) ; X = x~ + (I+E)^{-1} d, |(I+E)^{-1}d - d| <= |E| ||d||/(1-e) */
    C xt[MAXD], res[MAXD], d[MAXD]; double dn_ = 0;
    for (int i = 0; i < n; i++) xt[i] = rp(i, col);
    for (int i = 0; i < n; i++) { C s = (i == col) ? cr(pt(1)) : czero(); for (int k = 0; k < n; k++) s = csub(s, cmul(Q[i][k], xt[k])); res[i] = s; }
    for (int i = 0; i < n; i++) { C s = czero(); for (int k = 0; k < n; k++) s = cadd(s, cmul(rp(i, k), res[k])); d[i] = s; double mm = cmag(s); if (mm > dn_) dn_ = mm; }
    double tot = up(dn_ / dn(1 - e));
    for (int i = 0; i < n; i++) { double rr = up(erow[i] * tot); X[i][c] = cadd(cadd(xt[i], d[i]), cc(hull(-rr, rr), hull(-rr, rr))); }
    /* rows: y~ = e_col^T R, d' = (e_col^T - y~ Q) R ; Y = y~ + d'(I+F)^{-1} */
    C yt[MAXD];
    for (int j = 0; j < n; j++) yt[j] = rp(col, j);
    for (int j = 0; j < n; j++) { C s = (j == col) ? cr(pt(1)) : czero(); for (int k = 0; k < n; k++) s = csub(s, cmul(yt[k], Q[k][j])); res[j] = s; }
    dn_ = 0;
    for (int j = 0; j < n; j++) { C s = czero(); for (int k = 0; k < n; k++) s = cadd(s, cmul(res[k], rp(k, j))); d[j] = s; double mm = cmag(s); if (mm > dn_) dn_ = mm; }
    tot = up(dn_ / dn(1 - f));
    for (int j = 0; j < n; j++) { double rr = up(fcol[j] * tot); Y[c][j] = cadd(cadd(yt[j], d[j]), cc(hull(-rr, rr), hull(-rr, rr))); }
  }
  return 1;
}
static double vnorm3(C *v) { double s = 0; for (int i = 0; i < 3; i++) { double m = cmag(v[i]); s = up(s + up(m * m)); } return up(sqrt(s)); }
static Res box(I Fb, I *dCb, I *dLb) {
  Res res = { 0, 0, 0, 0, 0 }; BAD = 0;
  I Da = P[0], Db = P[1], J = P[2], t = P[3], Ge = P[4], Om = P[5], x = P[6], mL = P[7], psi = P[8];
  I two_f0 = mul(pt(2), F0); I T2 = sq(mul(two_f0, t)); I hT2 = sq(mul(two_f0, H));
  int K = 2 * N + 1, n = 3 * K;
  static M Dk[2 * MAXN + 1], Vk[2 * MAXN + 2], dV[2 * MAXN + 2][6];
  for (int k = 0; k < K; k++) {
    int h = k - N; I v = add(Fb, mul(pt(h), Om)); I v2 = sq(v);
    C b = cc(sub(sq(add(F0, Db)), v2), neg(mul(v, add(Ge, pt(1)))));
    C om = cc(sub(sq(sub(F0, DE)), v2), neg(mul(v, GM)));
    C op = cc(sub(sq(add(F0, DE)), v2), neg(mul(v, GM)));
    C d = cc(sub(sq(add(F0, Da)), v2), neg(mul(v, pt(3))));
    d = csub(d, cdiv(cr(T2), b));
    d = csub(d, cmul(cr(hT2), cadd(cdiv(cr(pt(1)), om), cdiv(cr(pt(1)), op))));
    M A = mzero(); for (int j = 0; j < 3; j++) A.e[j][j] = d;
    I c2fJ = mul(two_f0, J);
    for (int j = 0; j < 3; j++) { int q = (j + 1) % 3; A.e[j][q] = cadd(A.e[j][q], cr(c2fJ)); A.e[q][j] = cadd(A.e[q][j], cr(c2fJ)); }
    Dk[k] = A;
  }
  I base[3]; for (int j = 0; j < 3; j++) base[j] = divi(mul(pt(2 * j), PI_), pt(3));
  /* link l (0..K) couples harmonic n = l-N-1 and n+1, i.e. index k = l-1 and k = l */
  for (int l = 0; l <= K; l++) {
    int h = l - N - 1; I u = add(Fb, mul(pt(h), Om)), w = add(Fb, mul(pt(h + 1), Om));
    M V = mzero(); I uw = mul(u, w);
    for (int j = 0; j < 3; j++) {
      int q = (j + 1) % 3;
      C eL = cexpi(add(add(base[j], psi), dLb[j])), eC = cexpi(add(base[j], dCb[j]));
      C zL = cmul(cr(mul(F0, mL)), eL), zC = cmul(cr(mul(x, uw)), eC);
      C z = cadd(zL, zC);
      V.e[j][q] = cadd(V.e[j][q], z); V.e[q][j] = cadd(V.e[q][j], z);
      M gC = mzero(), gL = mzero(); C izC = cc(neg(zC.im), zC.re), izL = cc(neg(zL.im), zL.re);
      gC.e[j][q] = izC; gC.e[q][j] = izC; gL.e[j][q] = izL; gL.e[q][j] = izL;
      dV[l][j] = gC; dV[l][3 + j] = gL;
    }
    Vk[l] = V;
  }
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Q[i][j] = czero();
  for (int k = 0; k < K; k++) for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) Q[3 * k + a][3 * k + b] = Dk[k].e[a][b];
  for (int l = 1; l < K; l++) { M VH = mH(Vk[l]); for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) { Q[3 * (l - 1) + a][3 * l + b] = Vk[l].e[a][b]; Q[3 * l + a][3 * (l - 1) + b] = VH.e[a][b]; } }
  if (!finvn(n)) { res.fail = 2; return res; }
  int cols[9]; for (int a = 0; a < 3; a++) { cols[a] = 3 * N + a; cols[3 + a] = a; cols[6 + a] = 3 * (K - 1) + a; }
  static C X[MAXD][9], Y[9][MAXD];
  double e;
  if (!vsolve(n, cols, 9, X, Y, &e)) { res.fail = 3; res.e = e; return res; }
  res.e = e;
  /* ---- infinite tails.  W = V^H L_tail V on the end blocks, ||W||_2 <= omega = ||V||_2^2 tau. */
  I fmax_ = pt(Fb.b), fmin_ = pt(Fb.a);
  I vL = sub(mul(pt(N + 1), pt(P[5].a)), fmax_), vR = add(fmin_, mul(pt(N + 1), pt(P[5].a)));
  if (vL.a <= 0) { res.fail = 1; return res; }
  I denL = sub(mul(CLOW, sq(pt(vL.a))), KUP), denR = sub(mul(CLOW, sq(pt(vR.a))), KUP);
  if (denL.a <= 0 || denR.a <= 0) { res.fail = 1; return res; }
  double tauL = up(1 / denL.a), tauR = up(1 / denR.a);
  double vnL = mrow2(Vk[0]), vnR = mrow2(Vk[K]);
  double omL = up(up(vnL * vnL) * tauL), omR = up(up(vnR * vnR) * tauR), om = fmax(omL, omR);
  /* G = Q_N^{-1} on (ends x ends): 6x6, ||G||_2 <= Frobenius of the enclosure */
  double g2 = 0; for (int a = 3; a < 9; a++) for (int c = 3; c < 9; c++) { int row = cols[a]; double m = cmag(X[row][c]); g2 = up(g2 + up(m * m)); }
  double gn = up(sqrt(g2));
  if (!(up(gn * om) < 0.9)) { res.fail = 4; return res; }
  /* X^N on the end blocks (per RHS column c of block 0) */
  double zx = 0, zy = 0;       /* bounds of ||X^N_ends||_2, ||Y^N_ends||_2 (max over the 3 carrier columns) */
  for (int c = 0; c < 3; c++) { double s = 0, s2 = 0; for (int a = 3; a < 9; a++) { double m = cmag(X[cols[a]][c]); s = up(s + up(m * m)); double m2 = cmag(Y[c][cols[a]]); s2 = up(s2 + up(m2 * m2)); }
    s = up(sqrt(s)); s2 = up(sqrt(s2)); if (s > zx) zx = s; if (s2 > zy) zy = s2; }
  double qq = up(gn * om), zex = up(up(qq * zx) / dn(1 - qq)), zey = up(up(qq * zy) / dn(1 - qq));    /* ||Z_ends|| */
  /* Z_i = sum_{ends} Q_N^{-1}[i, ends] W (X_ends + Z_ends): |Z_i| <= ||Q^{-1}[i,ends]||_2 om (zx + zex) */
  static double radX[MAXD], radY[MAXD];
  for (int i = 0; i < n; i++) {
    double s = 0, s2 = 0; for (int a = 3; a < 9; a++) { double m = cmag(X[i][a]); s = up(s + up(m * m)); double m2 = cmag(Y[a][i]); s2 = up(s2 + up(m2 * m2)); }
    radX[i] = up(up(sqrt(s)) * up(om * up(zx + zex))); radY[i] = up(up(sqrt(s2)) * up(om * up(zy + zey)));
  }
  /* infinite-chain carrier columns/rows on the retained harmonics: enclosures X + Z, Y + Z */
  static M Xb[2 * MAXN + 1], Yb[2 * MAXN + 1];
  for (int k = 0; k < K; k++) for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) {
    double rx = radX[3 * k + a], ry = radY[3 * k + a];
    Xb[k].e[a][c] = cadd(X[3 * k + a][c], cc(hull(-rx, rx), hull(-rx, rx)));
    Yb[k].e[c][a] = cadd(Y[c][3 * k + a], cc(hull(-ry, ry), hull(-ry, ry)));
  }
  /* c2 = -i 2 f Ge T^2 / b0^2 */
  C b0 = cc(sub(sq(add(F0, Db)), sq(Fb)), neg(mul(Fb, add(Ge, pt(1)))));
  C num = cc(pt(0), neg(mul(mul(mul(pt(2), Fb), Ge), T2)));
  C c2 = cdiv(num, cmul(b0, b0));
  double c2m = cmag(c2);
  double srv = 0, sfw = 0;
  for (int j = 0; j < 6; j++) {
    M acc = mzero();
    for (int l = 1; l < K; l++) acc = madd(acc, madd(mmul(mmul(Yb[l - 1], dV[l][j]), Xb[l]), mmul(mmul(Yb[l], mH(dV[l][j])), Xb[l - 1])));
    C g01 = cmul(c2, acc.e[0][1]), g10 = cmul(c2, acc.e[1][0]);
    srv = up(srv + cmag(g01)); sfw = up(sfw + cmag(g10));
  }
  /* tail links (outside the retained window), summed over the 6 phases: geometric majorant (README) */
  double tail = 0;
  for (int side = 0; side < 2; side++) {
    double v = side ? vR.a : vL.a, den = side ? denR.a : denL.a;
    I num_ = add(mul(F0, pt(P[7].b)), mul(pt(P[6].b), sq(pt(v))));
    double rho = up(2 * up(num_.b / den));
    if (!(rho < 0.9)) { res.fail = 5; return res; }
    int kend = side ? K - 1 : 0;
    double Xn = 0, Yn = 0;
    for (int c = 0; c < 3; c++) { double s = 0, s2 = 0; for (int a = 0; a < 3; a++) { double m = cmag(Xb[kend].e[a][c]); s = up(s + up(m * m)); double m2 = cmag(Yb[kend].e[c][a]); s2 = up(s2 + up(m2 * m2)); } Xn = up(Xn + s); Yn = up(Yn + s2); }
    Xn = up(sqrt(Xn)); Yn = up(sqrt(Yn));        /* Frobenius norms of the 3x3 end blocks */
    double ssum = 0, prev = 0;
    for (int m = 1; m <= 100000; m++) {
      double nn = N + m;
      double fr = up(up(nn * P[5].b) + 1795.0);
      double g = up(3 * up(up(F0.b * P[7].b) + up(P[6].b * up(fr * fr))));
      double term = up(2 * up(g * up(pow(rho, 2 * m - 1) * (1 + 1e-12))));
      ssum = up(ssum + term); prev = term;
      if (m > 50 && term < 1e-30 * ssum) break;
    }
    ssum = up(ssum + up(prev * 10));
    tail = up(tail + up(up(Xn * Yn) * ssum));
  }
  tail = up(c2m * tail);
  res.tail = tail;
  res.rv = up(srv + tail); res.fw = up(sfw + tail);
  return res;
}
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s f_lo f_hi nf [nsplit_phase] [N]\n", argv[0]); return 2; }
  PI_ = hull(3.141592653589793, 3.1415926535897936);
  const char *PS[9] = { "6.8709752694307085", "37.07518716448752", "234.4644536541482", "265.51992620576743", "551.2585200924493",
                        "1061.538533470566", "0.11972498123692982", "304.44839236895575", "-0.03503459107886886" };
  I e5 = ival("0.00001");
  if (getenv("PBOX")) e5 = ival(getenv("PBOX"));
  for (int i = 0; i < 9; i++) { I c = ival(PS[i]); I r = i < 8 ? mul(pt(mag(c)), e5) : e5; P[i] = hull(sub(c, r).a, add(c, r).b); }
  F0 = ival("1750"); DE = ival("400"); GM = ival("5"); H = mul(ival("40"), iexp(neg(ival("0.96"))));
  CLOW = ival("0.66");
  RAD = mul(divi(PI_, pt(180)), ival(getenv("RADDEG") ? getenv("RADDEG") : "0.1"));      /* 0.1 deg in rad */
  /* K_up = 8e6 (9-box) + 6 f0 mL_max r (Weyl, |cos(a+b) - cos a| <= |b|) */
  KUP = add(ival("8000000"), mul(mul(pt(6), F0), mul(pt(P[7].b), pt(RAD.b))));
  double flo = atof(argv[1]), fhi = atof(argv[2]); int nf = atoi(argv[3]); int nph = argc > 4 ? atoi(argv[4]) : 1; if (argc > 5) N = atoi(argv[5]);
  if (N > MAXN || N < 2) return 2;
  double mrv = 0, mfw = 0, mtail = 0; int fails = 0; long nbox = 0;
  for (int i = 0; i < nf; i++) {
    /* f box endpoints: flo + (fhi-flo)*i/nf rounded outward (boxes overlap by rounding only) */
    I fa = add(pt(flo), divi(mul(sub(pt(fhi), pt(flo)), pt(i)), pt(nf))), fb = add(pt(flo), divi(mul(sub(pt(fhi), pt(flo)), pt(i + 1)), pt(nf)));
    I Fb = hull(fa.a, fb.b);
    /* phase split: each of the 6 phases into nph pieces (nph^6 boxes) */
    long tot = 1; for (int j = 0; j < 6; j++) tot *= nph;
    for (long c = 0; c < tot; c++) {
      I dC[3], dL[3]; long cc_ = c;
      for (int j = 0; j < 6; j++) {
        int idx = cc_ % nph; cc_ /= nph;
        I lo = add(neg(pt(RAD.b)), divi(mul(pt(2 * RAD.b), pt(idx)), pt(nph))), hi = add(neg(pt(RAD.b)), divi(mul(pt(2 * RAD.b), pt(idx + 1)), pt(nph)));
        I d = hull(lo.a, hi.b); if (j < 3) dC[j] = d; else dL[j - 3] = d;
      }
      Res r = box(Fb, dC, dL); nbox++;
      if (r.fail) { fails++; printf("FAIL(%d) box f=[%.17g,%.17g] phase-cell %ld e=%g\n", r.fail, Fb.a, Fb.b, c, r.e); continue; }
      if (r.rv > mrv) mrv = r.rv; if (r.fw > mfw) mfw = r.fw; if (r.tail > mtail) mtail = r.tail; if (getenv("DBG")) fprintf(stderr, "box f=[%.6f,%.6f] rv %.8f fw %.8f tail %.2e e %.3g\n", Fb.a, Fb.b, r.rv, r.fw, r.tail, r.e);
    }
  }
  int ok = !fails && mrv < 0.83843509 && mfw < 0.97695177;
  printf("{\"f\": [%s, %s], \"nf\": %d, \"phase_split\": %d, \"N\": %d, \"boxes\": %ld, \"failed_boxes\": %d, "
         "\"sup_sum_dSrv_upper\": %.10f, \"sup_sum_dSfw_upper\": %.10f, \"tail_per_phase_upper\": %.3e, "
         "\"target_rv\": 0.83843509, \"target_fw\": 0.97695177, \"certified\": %s}\n",
         argv[1], argv[2], nf, nph, N, nbox, fails, mrv, mfw, mtail, ok ? "true" : "false");
  return ok ? 0 : 1;
}
