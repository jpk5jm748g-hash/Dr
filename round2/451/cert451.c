/* 451: validated continuous-time enclosure, part 1 (trajectory side), for the author's parked-support mooring model
   (a451/mooring_v8.py, exact straight tension-only lines, nonlinear heave hydrostatics, linear radiation memory).
   State x = (q0, q1, v0, v1, X_1..X_n, Z_1..Z_n):
       q' = v,  m v' = F(t) - g(q) - d v - sum_j w_j Z_j e_{idx_j},  X_j' = Z_j,  Z_j' = v_{idx_j} - 2 ga_j Z_j - om_j^2 X_j,
       g(q) = (hydro(q0) + ff0(q), K1 q1 + ff1(q))  (ff = line forces of mooring_v8.lines incl. -3 pret),
       F_i(t) = Re sum_k c_ik exp(-2 pi i f_k t).
   1. RK4 (step h) gives nodes x_j; the approximate solution x~ is the C^1 cubic Hermite interpolant of
      (x_j, f(x_j,t_j)) -- an exact function, continuous with continuous derivative.
   2. Defect r = x~' - f(x~, t): on every step, sup|r_m| <= max(|r_m(t_j)|, |r_m(t_j+h)|) + h^2/8 sup|r_m''|
      (linear interpolation of r between the step ends), where r(t_j) = f_j(float) - f(x_j, t_j) is enclosed in
      interval arithmetic and r'' = x~''' - L x~'' - (F'' - d^2/dt^2 g(q~(t)))/m is enclosed with second-order
      interval Taylor jets over the step (Bernstein hulls of q~, q~', q~'').
   3. With an a priori error box |e_q| <= EPS (checked a posteriori by final451.py), it encloses over every step box
      q~([t_j,t_j+h]) + [-EPS, EPS]: the Jacobian dg/dq (for the small-gain constant), every line extension
      (all lines taut <=> lower bound > 0), tension min and max, |q0| < a.
   Rounding: binary64 round-to-nearest, every + - * / sqrt widened by one ulp outward (IEEE correct rounding);
   sin, cos, asin widened by 16 ulp (libm assumption, as in round 1).
   usage: cert451 <model.txt> <h> <eps_q0> <eps_q1> <out.json>  [T = 1500] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef struct { double lo, hi; } I;
static inline double dn(double x) { return nextafter(x, -INFINITY); }
static inline double up(double x) { return nextafter(x, INFINITY); }
static inline I ic(double x) { I r = {x, x}; return r; }
static inline I ii(double a, double b) { I r = {a, b}; return r; }
static inline I iadd(I a, I b) { return ii(dn(a.lo + b.lo), up(a.hi + b.hi)); }
static inline I isub(I a, I b) { return ii(dn(a.lo - b.hi), up(a.hi - b.lo)); }
static inline I ineg(I a) { return ii(-a.hi, -a.lo); }
static inline I imul(I a, I b) {
  double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
  double lo = fmin(fmin(p1, p2), fmin(p3, p4)), hi = fmax(fmax(p1, p2), fmax(p3, p4)); return ii(dn(lo), up(hi)); }
static inline I isqr(I a) { double l = fabs(a.lo), h = fabs(a.hi); double mx = fmax(l, h), mn = (a.lo <= 0 && a.hi >= 0) ? 0 : fmin(l, h);
  return ii(mn == 0 ? 0 : dn(mn * mn), up(mx * mx)); }
static int bad = 0;
static inline I idiv(I a, I b) { if (b.lo <= 0 && b.hi >= 0) { bad |= 1; return ii(-INFINITY, INFINITY); }
  double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
  return ii(dn(fmin(fmin(p1, p2), fmin(p3, p4))), up(fmax(fmax(p1, p2), fmax(p3, p4)))); }
static inline I isqrt_(I a) { if (a.lo < 0) { bad |= 2; return ii(0, up(sqrt(fmax(a.hi, 0)))); } return ii(dn(sqrt(a.lo)), up(sqrt(a.hi))); }
static inline I iscal(I a, double c) { return imul(a, ic(c)); }
static inline I ihull(I a, I b) { return ii(fmin(a.lo, b.lo), fmax(a.hi, b.hi)); }
static inline double imag_(I a) { return fmax(fabs(a.lo), fabs(a.hi)); }
#define LIBM (16 * 1.1102230246251565e-16)
static I icos(I a) { double m = 0.5 * (a.lo + a.hi), r = up(0.5 * (a.hi - a.lo)) + fabs(m) * 4.5e-16; double c = cos(m);
  return ii(fmax(-1, dn(c - r - LIBM)), fmin(1, up(c + r + LIBM))); }
static I isin(I a) { double m = 0.5 * (a.lo + a.hi), r = up(0.5 * (a.hi - a.lo)) + fabs(m) * 4.5e-16; double s = sin(m);
  return ii(fmax(-1, dn(s - r - LIBM)), fmin(1, up(s + r + LIBM))); }
static I iasin(I a) { if (a.lo < -1 || a.hi > 1) { bad |= 4; return ii(-2, 2); } return ii(dn(asin(a.lo) - 2 * LIBM), up(asin(a.hi) + 2 * LIBM)); }
/* second-order Taylor jets in one variable (value, first, second derivative), interval coefficients */
typedef struct { I v, d, dd; } J;
static inline J jc(double c) { J r = {ic(c), ic(0), ic(0)}; return r; }
static inline J jadd(J a, J b) { J r = {iadd(a.v, b.v), iadd(a.d, b.d), iadd(a.dd, b.dd)}; return r; }
static inline J jsub(J a, J b) { J r = {isub(a.v, b.v), isub(a.d, b.d), isub(a.dd, b.dd)}; return r; }
static inline J jscal(J a, double c) { J r = {iscal(a.v, c), iscal(a.d, c), iscal(a.dd, c)}; return r; }
static inline J jaddc(J a, double c) { a.v = iadd(a.v, ic(c)); return a; }
static inline J jmul(J a, J b) { J r; r.v = imul(a.v, b.v); r.d = iadd(imul(a.d, b.v), imul(a.v, b.d));
  r.dd = iadd(iadd(imul(a.dd, b.v), iscal(imul(a.d, b.d), 2.0)), imul(a.v, b.dd)); return r; }
static inline J jdiv(J a, J b) { J q; q.v = idiv(a.v, b.v); q.d = idiv(isub(a.d, imul(q.v, b.d)), b.v);
  q.dd = idiv(isub(isub(a.dd, iscal(imul(q.d, b.d), 2.0)), imul(q.v, b.dd)), b.v); return q; }
static inline J jsqrt(J a) { J s; s.v = isqrt_(a.v); I two_s = iscal(s.v, 2.0); s.d = idiv(a.d, two_s);
  s.dd = idiv(isub(a.dd, iscal(isqr(s.d), 2.0)), two_s); return s; }
static inline J jsin(J a) { J r; I s = isin(a.v), c = icos(a.v); r.v = s; r.d = imul(c, a.d); r.dd = iadd(ineg(imul(s, isqr(a.d))), imul(c, a.dd)); return r; }
static inline J jcos(J a) { J r; I s = isin(a.v), c = icos(a.v); r.v = c; r.d = ineg(imul(s, a.d)); r.dd = isub(ineg(imul(c, isqr(a.d))), imul(s, a.dd)); return r; }
/* model */
static int n, nf; static double m0, m1, d0, d1, K0, K1, A_, pret, kl, *fk, *c0r, *c0i, *c1r, *c1i, *w, *om, *ga; static int *ix;
static int N;
static int taut_ok = 1; static double ext_min = 1e300;
/* g(q) as jets, plus line extensions (value intervals) */
static void gjet(J q0, J q1, J *g0, J *g1, I ext[3]) {
  /* heave hydrostatics (nonlinear_v5.hydro kind 0), odd extension, valid for |q0| < a */
  I a2 = ic(A_ * A_);
  I u = isub(ic(1), idiv(isqr(q0.v), a2));
  if (u.lo <= 0) bad |= 8;
  I su = isqrt_(u);
  I hv = iscal(iadd(imul(q0.v, su), iscal(iasin(idiv(q0.v, ic(A_))), A_)), 0.5 * K0);
  I h1 = iscal(su, K0);                                       /* hydro' */
  I h2 = ineg(idiv(iscal(q0.v, K0), imul(a2, su)));           /* hydro'' */
  J H; H.v = hv; H.d = imul(h1, q0.d); H.dd = iadd(imul(h2, isqr(q0.d)), imul(h1, q0.dd));
  /* lines (mooring_v8.lines) */
  J b = jscal(q1, 1.0 / 6.0);  /* 1/6 not exact: widen */
  b.v = iadd(b.v, ii(-fabs(b.v.lo) * 2.3e-16 - 1e-300, fabs(b.v.hi) * 2.3e-16 + 1e-300));
  b.d = iadd(b.d, ii(-imag_(b.d) * 2.3e-16, imag_(b.d) * 2.3e-16)); b.dd = iadd(b.dd, ii(-imag_(b.dd) * 2.3e-16, imag_(b.dd) * 2.3e-16));
  J cb = jcos(b), sb = jsin(b);
  double l0 = 113 - pret / 1e6;
  J ff0 = jc(0), ff1 = jc(0);
  for (int j = 0; j < 3; j++) {
    double x = j == 0 ? 6.0 : -3.0;   /* 6 cos(2 pi j/3) = 6, -3, -3 in exact arithmetic */
    /* mooring_v8 computes x = 6*np.cos(j*2*np.pi/3) in floating point: for j = 1, 2 that is -2.9999999999999987 /
       -3.0000000000000027; enclose all three values: */
    double xf = 6 * cos(j * 2 * M_PI / 3);
    J X; X.v = ii(dn(fmin(x, xf) - 1e-15), up(fmax(x, xf) + 1e-15)); X.d = ic(0); X.dd = ic(0);
    J dx = jmul(X, jaddc(cb, -1.0));
    J dz = jadd(jaddc(q0, 113.0), jmul(X, sb));
    J l = jsqrt(jadd(jmul(dx, dx), jmul(dz, dz)));
    J e = jaddc(l, -l0); ext[j] = e.v;
    if (!(e.v.lo > 0)) taut_ok = 0;
    if (e.v.lo < ext_min) ext_min = e.v.lo;
    J t = jscal(e, kl);
    ff0 = jadd(ff0, jdiv(jmul(t, dz), l));
    J xs6 = jscal(jmul(X, sb), -1.0 / 6.0), xc6 = jscal(jmul(X, cb), 1.0 / 6.0);
    xs6.v = iadd(xs6.v, ii(-imag_(xs6.v) * 3e-16, imag_(xs6.v) * 3e-16)); xc6.v = iadd(xc6.v, ii(-imag_(xc6.v) * 3e-16, imag_(xc6.v) * 3e-16));
    xs6.d = iadd(xs6.d, ii(-imag_(xs6.d) * 3e-16, imag_(xs6.d) * 3e-16)); xc6.d = iadd(xc6.d, ii(-imag_(xc6.d) * 3e-16, imag_(xc6.d) * 3e-16));
    xs6.dd = iadd(xs6.dd, ii(-imag_(xs6.dd) * 3e-16, imag_(xs6.dd) * 3e-16)); xc6.dd = iadd(xc6.dd, ii(-imag_(xc6.dd) * 3e-16, imag_(xc6.dd) * 3e-16));
    ff1 = jadd(ff1, jdiv(jmul(t, jadd(jmul(dx, xs6), jmul(dz, xc6))), l));
  }
  ff0 = jaddc(ff0, -3 * pret);
  *g0 = jadd(H, ff0);
  J kq; kq.v = iscal(q1.v, K1); kq.d = iscal(q1.d, K1); kq.dd = iscal(q1.dd, K1);
  *g1 = jadd(kq, ff1);
}
/* float model for RK4 (mirrors mooring_v8.rhs8 restricted to coordinates 0,1) */
static void gfloat(double q0, double q1, double *g0, double *g1) {
  double x = fmin(fabs(q0), A_), hh = K0 * .5 * (x * sqrt(fmax(0., 1 - (x / A_) * (x / A_))) + A_ * asin(x / A_));
  double b = q1 / 6., c = cos(b), s = sin(b), l0 = 113 - pret / 1e6, f0 = 0, f1 = 0;
  for (int j = 0; j < 3; j++) { double X = 6 * cos(j * 2 * M_PI / 3), dx = X * (c - 1), dz = 113 + q0 + X * s, l = sqrt(dx * dx + dz * dz);
    double e = fmax(0., l - l0), t = kl * e; f0 += t * dz / l; f1 += t * (dx * (-X * s / 6) + dz * X * c / 6) / l; }
  f0 -= 3 * pret; *g0 = copysign(hh, q0) + f0; *g1 = K1 * q1 + f1;
}
static void forcef(double t, double *F0, double *F1) { double a = 0, b = 0;
  for (int k = 0; k < nf; k++) { double th = 2 * M_PI * fk[k] * t, c = cos(th), s = sin(th); a += c0r[k] * c + c0i[k] * s; b += c1r[k] * c + c1i[k] * s; }
  *F0 = a; *F1 = b; }
static void rhs(const double *x, double t, double *o) {
  double F0, F1, g0, g1; forcef(t, &F0, &F1); gfloat(x[0], x[1], &g0, &g1);
  double r0 = 0, r1 = 0; const double *X = x + 4, *Z = x + 4 + n;
  for (int j = 0; j < n; j++) { if (ix[j] == 0) r0 += w[j] * Z[j]; else r1 += w[j] * Z[j]; }
  o[0] = x[2]; o[1] = x[3]; o[2] = (F0 - g0 - d0 * x[2] - r0) / m0; o[3] = (F1 - g1 - d1 * x[3] - r1) / m1;
  for (int j = 0; j < n; j++) { o[4 + j] = Z[j]; o[4 + n + j] = x[2 + ix[j]] - 2 * ga[j] * Z[j] - om[j] * om[j] * X[j]; }
}
/* interval forcing and its second derivative at a time interval */
static void forceI(I t, I *F0, I *F1, I *F0dd, I *F1dd) {
  I a = ic(0), b = ic(0), add = ic(0), bdd = ic(0); I twopi = ii(6.283185307179586, 6.283185307179587);
  for (int k = 0; k < nf; k++) { I wk = iscal(twopi, fk[k]); I th = imul(wk, t); I c = icos(th), s = isin(th);
    I p0 = iadd(iscal(c, c0r[k]), iscal(s, c0i[k])), p1 = iadd(iscal(c, c1r[k]), iscal(s, c1i[k])); I w2 = isqr(wk);
    a = iadd(a, p0); b = iadd(b, p1); add = isub(add, imul(w2, p0)); bdd = isub(bdd, imul(w2, p1)); }
  *F0 = a; *F1 = b; *F0dd = add; *F1dd = bdd; }
/* interval RHS at an exact point (float state x, float time t) */
static void rhsI(const double *x, double t, I *o) {
  I F0, F1, F0dd, F1dd; forceI(ic(t), &F0, &F1, &F0dd, &F1dd);
  J q0 = {ic(x[0]), ic(0), ic(0)}, q1 = {ic(x[1]), ic(0), ic(0)}, g0, g1; I ext[3];
  int keep = taut_ok; double em = ext_min; gjet(q0, q1, &g0, &g1, ext); taut_ok = keep; ext_min = em;
  /* lines() uses max(0, l - l0): the jet code assumes taut lines; at nodes this is checked separately */
  I r0 = ic(0), r1 = ic(0);
  for (int j = 0; j < n; j++) { I t_ = iscal(ic(x[4 + n + j]), w[j]); if (ix[j] == 0) r0 = iadd(r0, t_); else r1 = iadd(r1, t_); }
  o[0] = ic(x[2]); o[1] = ic(x[3]);
  o[2] = idiv(isub(isub(isub(F0, g0.v), iscal(ic(x[2]), d0)), r0), ic(m0));
  o[3] = idiv(isub(isub(isub(F1, g1.v), iscal(ic(x[3]), d1)), r1), ic(m1));
  for (int j = 0; j < n; j++) { o[4 + j] = ic(x[4 + n + j]);
    o[4 + n + j] = isub(isub(ic(x[2 + ix[j]]), iscal(ic(x[4 + n + j]), 2 * ga[j])), imul(isqr(ic(om[j])), ic(x[4 + j]))); }
}
/* linear part L applied to an interval vector (for x~''): rows q: v; v: (-d v - sum w Z)/m; X: Z; Z: v - 2 ga Z - om^2 X */
static void Lmul(const I *y, I *o) {
  I r0 = ic(0), r1 = ic(0);
  for (int j = 0; j < n; j++) { I t_ = iscal(y[4 + n + j], w[j]); if (ix[j] == 0) r0 = iadd(r0, t_); else r1 = iadd(r1, t_); }
  o[0] = y[2]; o[1] = y[3];
  o[2] = idiv(ineg(iadd(iscal(y[2], d0), r0)), ic(m0)); o[3] = idiv(ineg(iadd(iscal(y[3], d1), r1)), ic(m1));
  for (int j = 0; j < n; j++) { o[4 + j] = y[4 + n + j];
    o[4 + n + j] = isub(isub(y[2 + ix[j]], iscal(y[4 + n + j], 2 * ga[j])), imul(isqr(ic(om[j])), y[4 + j])); }
}
int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage: cert451 model.txt h eps_q0 eps_q1 out.json [T]\n"); return 2; }
  FILE *f = fopen(argv[1], "r"); if (!f) return 2;
  if (fscanf(f, "%d %d", &n, &nf) != 2) return 2;
  if (fscanf(f, "%lf %lf %lf %lf %lf %lf %lf %lf %lf", &m0, &m1, &d0, &d1, &K0, &K1, &A_, &pret, &kl) != 9) return 2;
  fk = malloc(nf * 8); c0r = malloc(nf * 8); c0i = malloc(nf * 8); c1r = malloc(nf * 8); c1i = malloc(nf * 8);
  for (int k = 0; k < nf; k++) if (fscanf(f, "%lf %lf %lf %lf %lf", fk + k, c0r + k, c0i + k, c1r + k, c1i + k) != 5) return 2;
  w = malloc(n * 8); om = malloc(n * 8); ga = malloc(n * 8); ix = malloc(n * sizeof(int));
  for (int j = 0; j < n; j++) if (fscanf(f, "%lf %lf %lf %d", w + j, om + j, ga + j, ix + j) != 4) return 2;
  fclose(f);
  double h = atof(argv[2]), E0 = atof(argv[3]), E1 = atof(argv[4]), T = argc > 6 ? atof(argv[6]) : 1500.0;
  N = 4 + 2 * n; long ns = lround(T / h);
  double *x0 = calloc(N, 8), *x1 = calloc(N, 8), *f0 = calloc(N, 8), *f1 = calloc(N, 8), *k1 = calloc(N, 8), *k2 = calloc(N, 8), *k3 = calloc(N, 8), *k4 = calloc(N, 8), *tmp = calloc(N, 8);
  double *rho = calloc(N, 8), *rend0 = calloc(N, 8), *rend1 = calloc(N, 8);
  I *fi = malloc(N * sizeof(I)), *X2a = malloc(N * sizeof(I)), *X2b = malloc(N * sizeof(I)), *X3 = malloc(N * sizeof(I)), *La = malloc(N * sizeof(I)), *Lb = malloc(N * sizeof(I));
  I dg[2][2] = {{{1e300, -1e300}, {1e300, -1e300}}, {{1e300, -1e300}, {1e300, -1e300}}};
  I Tl[3] = {{1e300, -1e300}, {1e300, -1e300}, {1e300, -1e300}}; double q0max = 0, q1max = 0, sTmin = 1e300, sTmax = -1e300, rmaxdd = 0;
  rhs(x0, 0.0, f0);
  rhsI(x0, 0.0, fi); for (int m = 0; m < N; m++) rend0[m] = fmax(fabs(f0[m] - fi[m].lo), fabs(f0[m] - fi[m].hi));
  double l0 = 113 - pret / 1e6;
  for (long s = 0; s < ns; s++) {
    double t = s * h, tn = (s + 1 == ns) ? T : (s + 1) * h, hs = tn - t;
    /* RK4 */
    rhs(x0, t, k1); for (int m = 0; m < N; m++) tmp[m] = x0[m] + .5 * hs * k1[m];
    rhs(tmp, t + .5 * hs, k2); for (int m = 0; m < N; m++) tmp[m] = x0[m] + .5 * hs * k2[m];
    rhs(tmp, t + .5 * hs, k3); for (int m = 0; m < N; m++) tmp[m] = x0[m] + hs * k3[m];
    rhs(tmp, tn, k4); for (int m = 0; m < N; m++) x1[m] = x0[m] + hs / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]);
    rhs(x1, tn, f1);
    rhsI(x1, tn, fi); for (int m = 0; m < N; m++) rend1[m] = fmax(fabs(f1[m] - fi[m].lo), fabs(f1[m] - fi[m].hi));
    /* Hermite derivatives (interval): X3 const, X2 at both ends */
    I H = ic(hs), H2 = isqr(H), H3 = imul(H2, H);
    for (int m = 0; m < N; m++) {
      I dxm = isub(ic(x1[m]), ic(x0[m])), sf = iadd(ic(f0[m]), ic(f1[m]));
      X3[m] = iadd(idiv(iscal(dxm, -12.0), H3), idiv(iscal(sf, 6.0), H2));
      X2a[m] = isub(idiv(iscal(dxm, 6.0), H2), idiv(iadd(iscal(ic(f0[m]), 4.0), iscal(ic(f1[m]), 2.0)), H));
      X2b[m] = iadd(idiv(iscal(dxm, -6.0), H2), idiv(iadd(iscal(ic(f0[m]), 2.0), iscal(ic(f1[m]), 4.0)), H));
    }
    Lmul(X2a, La); Lmul(X2b, Lb);
    /* Bernstein hulls of q~, q~', q~'' over the step */
    J qj[2];
    for (int c = 0; c < 2; c++) {
      I b0 = ic(x0[c]), b3 = ic(x1[c]), b1 = iadd(b0, idiv(imul(H, ic(f0[c])), ic(3))), b2 = isub(b3, idiv(imul(H, ic(f1[c])), ic(3)));
      I v = ihull(ihull(b0, b1), ihull(b2, b3));
      I d1_ = idiv(iscal(isub(b1, b0), 3), H), d2_ = idiv(iscal(isub(b2, b1), 3), H), d3_ = idiv(iscal(isub(b3, b2), 3), H);
      I dd1 = idiv(iscal(iadd(isub(b2, iscal(b1, 2)), b0), 6), H2), dd2 = idiv(iscal(iadd(isub(b3, iscal(b2, 2)), b1), 6), H2);
      qj[c].v = v; qj[c].d = ihull(ihull(d1_, d2_), d3_); qj[c].dd = ihull(dd1, dd2);
    }
    J g0, g1; I ext[3]; gjet(qj[0], qj[1], &g0, &g1, ext);
    I F0, F1, F0dd, F1dd; forceI(ii(t, tn), &F0, &F1, &F0dd, &F1dd);
    for (int m = 0; m < N; m++) {
      I ea = isub(X3[m], La[m]), eb = isub(X3[m], Lb[m]); double e = fmax(imag_(ea), imag_(eb));
      if (m == 2) e = up(e + imag_(idiv(isub(F0dd, g0.dd), ic(m0))));
      if (m == 3) e = up(e + imag_(idiv(isub(F1dd, g1.dd), ic(m1))));
      double r = up(fmax(rend0[m], rend1[m]) + up(up(hs * hs) / 8 * e) * (1 + 1e-15));
      if (r > rho[m]) rho[m] = r;
      if (m < 4 && e > rmaxdd) rmaxdd = e;
    }
    /* boxes with the a priori error: Jacobian of g, line extensions/tensions */
    J qb0 = {iadd(qj[0].v, ii(-E0, E0)), ic(1), ic(0)}, qb1 = {iadd(qj[1].v, ii(-E1, E1)), ic(0), ic(0)};
    J a0, a1; gjet(qb0, qb1, &a0, &a1, ext);
    dg[0][0] = ihull(dg[0][0], a0.d); dg[1][0] = ihull(dg[1][0], a1.d);
    for (int j = 0; j < 3; j++) Tl[j] = ihull(Tl[j], iscal(ext[j], kl));
    qb0.d = ic(0); qb1.d = ic(1); gjet(qb0, qb1, &a0, &a1, ext);
    dg[0][1] = ihull(dg[0][1], a0.d); dg[1][1] = ihull(dg[1][1], a1.d);
    q0max = fmax(q0max, imag_(qb0.v)); q1max = fmax(q1max, imag_(qb1.v));
    /* plain samples at the node (for comparison with the author's sampled table) */
    { double b = x1[1] / 6., c = cos(b), sn = sin(b);
      for (int j = 0; j < 3; j++) { double X = 6 * cos(j * 2 * M_PI / 3), dx = X * (c - 1), dz = 113 + x1[0] + X * sn, l = sqrt(dx * dx + dz * dz), tt = kl * fmax(0, l - l0);
        if (tt < sTmin) sTmin = tt; if (tt > sTmax) sTmax = tt; } }
    memcpy(x0, x1, N * 8); memcpy(f0, f1, N * 8); memcpy(rend0, rend1, N * 8);
    if (s % 100000 == 0) fprintf(stderr, "t=%.1f q0=%.4f rho_v0=%.3e taut=%d\n", t, x0[0], rho[2], taut_ok);
  }
  FILE *o = fopen(argv[5], "w");
  fprintf(o, "{\"h\":%.17g,\"T\":%.17g,\"steps\":%ld,\"eps_q\":[%.17g,%.17g],\"pretension\":%.17g,\"taut_ok\":%d,\"interval_flags\":%d,"
             "\"ext_min_lower\":%.17g,\"q0_abs_max\":%.17g,\"q1_abs_max\":%.17g,\"a\":%.17g,\"sampled_T_min\":%.17g,\"sampled_T_max\":%.17g,"
             "\"rpp_max\":%.17g,", h, T, ns, E0, E1, pret, taut_ok, bad, ext_min, q0max, q1max, A_, sTmin, sTmax, rmaxdd);
  fprintf(o, "\"dg\":[[[%.17g,%.17g],[%.17g,%.17g]],[[%.17g,%.17g],[%.17g,%.17g]]],", dg[0][0].lo, dg[0][0].hi, dg[0][1].lo, dg[0][1].hi, dg[1][0].lo, dg[1][0].hi, dg[1][1].lo, dg[1][1].hi);
  fprintf(o, "\"T_lines\":[[%.17g,%.17g],[%.17g,%.17g],[%.17g,%.17g]],\"rho\":[", Tl[0].lo, Tl[0].hi, Tl[1].lo, Tl[1].hi, Tl[2].lo, Tl[2].hi);
  for (int m = 0; m < N; m++) fprintf(o, "%s%.17g", m ? "," : "", rho[m]);
  fprintf(o, "]}\n"); fclose(o);
  fprintf(stderr, "done: taut %d flags %d, T_line ranges [%.1f, %.1f] N, sampled [%.1f, %.1f], rho_v=(%.3e, %.3e)\n", taut_ok, bad,
          fmin(fmin(Tl[0].lo, Tl[1].lo), Tl[2].lo), fmax(fmax(Tl[0].hi, Tl[1].hi), Tl[2].hi), sTmin, sTmax, rho[2], rho[3]);
  return 0;
}
