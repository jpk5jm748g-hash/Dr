/* Outward-rounded evaluation of the R32 fixed-source boundary residual at N nodes.
   All arithmetic: IEEE binary64 with the rounding mode fixed to +infinity; lower bounds are
   computed as negated upper bounds of negated quantities. Only + - * / sqrt are used inside
   the loops (all correctly rounded in IEEE 754); transcendental values come from consts_N.txt.
   Usage: cert N j0 j1 out.txt   (targets j0 <= j < j1) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
typedef struct { double lo, hi; } I;
static inline I mk(double a, double b) { I r = {a, b}; return r; }
static inline I cst(double a) { return mk(a, a); }
static inline I add(I a, I b) { return mk(-((-a.lo) - b.lo), a.hi + b.hi); }
static inline I sub(I a, I b) { return mk(-(b.hi - a.lo), a.hi - b.lo); }
static inline I neg(I a) { return mk(-a.hi, -a.lo); }
static inline double mulup(double x, double y) { return x * y; }
static inline double muldn(double x, double y) { return -((-x) * y); }
static inline I mul(I a, I b) {
  double h = fmax(fmax(mulup(a.lo, b.lo), mulup(a.lo, b.hi)), fmax(mulup(a.hi, b.lo), mulup(a.hi, b.hi)));
  double l = fmin(fmin(muldn(a.lo, b.lo), muldn(a.lo, b.hi)), fmin(muldn(a.hi, b.lo), muldn(a.hi, b.hi)));
  return mk(l, h);
}
static inline I sqr(I a) {
  if (a.lo >= 0) return mk(muldn(a.lo, a.lo), mulup(a.hi, a.hi));
  if (a.hi <= 0) return mk(muldn(a.hi, a.hi), mulup(a.lo, a.lo));
  return mk(0.0, fmax(mulup(a.lo, a.lo), mulup(a.hi, a.hi)));
}
static inline I divi(I a, I b) {
  if (!(b.lo > 0 || b.hi < 0)) { fprintf(stderr, "division by interval containing 0\n"); exit(3); }
  double q[4] = {a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi};
  double r[4] = {-((-a.lo) / b.lo), -((-a.lo) / b.hi), -((-a.hi) / b.lo), -((-a.hi) / b.hi)};
  double h = fmax(fmax(q[0], q[1]), fmax(q[2], q[3])), l = fmin(fmin(r[0], r[1]), fmin(r[2], r[3]));
  return mk(l, h);
}
static inline I sqrti(I a) {
  if (a.lo < 0) { fprintf(stderr, "sqrt of negative\n"); exit(3); }
  double h = sqrt(a.hi), l = sqrt(a.lo);
  l = nextafter(l, 0.0); if (l < 0) l = 0;
  return mk(l, h);
}
static inline I scal(I a, double c) { return mul(a, cst(c)); }
static inline I hull(I a, I b) { return mk(fmin(a.lo, b.lo), fmax(a.hi, b.hi)); }
static int N;
static I PI, SQ5, *S, *C, *L;
static I GLx[16], GLw[16];
static double rd(const char *s) { return strtod(s, NULL); }
static void load(const char *fn) {
  FILE *f = fopen(fn, "r"); char name[64], a[64], b[64];
  S = calloc(N, sizeof(I)); C = calloc(N, sizeof(I)); L = calloc(N, sizeof(I));
  while (fscanf(f, "%63s %63s %63s", name, a, b) == 3) {
    I v = mk(rd(a), rd(b));
    if (!strcmp(name, "PI")) PI = v; else if (!strcmp(name, "SQ5")) SQ5 = v;
    else if (name[0] == 'S') S[atoi(name + 1)] = v; else if (name[0] == 'C') C[atoi(name + 1)] = v;
    else if (name[0] == 'L') L[atoi(name + 1)] = v;
  }
  fclose(f);
  f = fopen("gl16.txt", "r"); char t[8], c[64], d[64]; int i = 0;
  while (fscanf(f, "%7s %63s %63s %63s %63s", t, a, b, c, d) == 5) { GLx[i] = mk(rd(a), rd(b)); GLw[i] = mk(rd(c), rd(d)); i++; }
  fclose(f); if (i != 16) { fprintf(stderr, "gl16\n"); exit(2); }
}
static I MU; /* 4 pi 1e-7 */
static int maxit = 0;
/* g(u) = K(m) T(m) / k with m = 1-u, k = sqrt(m), T = sum_{n>=1} 2^n c_n^2 (AGM), enclosed for a
   point value u0 (degenerate input).  g = ((2-m)K - 2E)/k is increasing in k (positive power series). */
static I gpt(double u0) {
  I u = cst(u0), m = sub(cst(1.0), u);
  I a = cst(1.0), b = sqrti(u), T = cst(0.0);
  double p2 = 1.0; int it;
  for (it = 0; it < 80; it++) {
    I c = scal(sub(a, b), 0.5);
    I an = scal(add(a, b), 0.5), bn = sqrti(mul(a, b));
    p2 *= 2.0;
    T = add(T, scal(sqr(c), p2));
    a = an; b = bn;
    double cu = fmax(fabs(c.lo), fabs(c.hi));
    if (it > 2 && p2 * cu * cu < 1e-20 * T.lo) break;
  }
  if (it > maxit) maxit = it;
  I c = scal(sub(a, b), 0.5);
  double cu = fmax(fabs(c.lo), fabs(c.hi)), eps = cu / (4.0 * b.lo);
  if (eps > 0.25) { fprintf(stderr, "AGM tail\n"); exit(4); }
  double tail = (p2 * 2.0) * cu * cu / (1.0 - 2.0 * eps * eps);
  T = add(T, mk(0.0, tail));
  I agm = mk(b.lo, a.hi);
  I K = divi(PI, scal(agm, 2.0));
  return divi(mul(K, T), sqrti(m));
}
/* ring Green function (flux per radian per ampere): G = mu sqrt(R Rs) g(k) / (2 pi) */
static I green(I R, I Z, I Rs, I Zs) {
  I dz2 = sqr(sub(Z, Zs));
  I D = add(sqr(add(R, Rs)), dz2);
  I d2 = add(sqr(sub(R, Rs)), dz2);
  I u = divi(d2, D);
  if (u.lo <= 0) { fprintf(stderr, "u<=0\n"); exit(5); }
  if (u.hi >= 1) { fprintf(stderr, "u>=1\n"); exit(5); }
  I glo = gpt(u.hi), ghi = (u.hi == u.lo) ? glo : gpt(u.lo);
  I g = mk(glo.lo, ghi.hi);
  return divi(mul(MU, mul(sqrti(mul(R, Rs)), g)), scal(PI, 2.0));
}
int main(int argc, char **argv) {
  fesetround(FE_UPWARD);
  N = atoi(argv[1]); int j0 = atoi(argv[2]), j1 = atoi(argv[3]);
  char fn[64]; sprintf(fn, "consts_%d.txt", N); load(fn);
  MU = scal(scal(PI, 4.0), 1e-7);  /* 1e-7 is not exact in binary: enclose it */
  { I e7 = mk(nextafter(1e-7, 0), nextafter(1e-7, 1)); MU = mul(scal(PI, 4.0), e7); }
  I kap = divi(cst(17.0), cst(10.0));
  I psia = mk(nextafter(1.74476131889, 0), nextafter(1.74476131891, 10));
  I Cc = divi(scal(psia, 2.0), mul(scal(kap, 3.0), MU));
  I B = divi(cst(15.0), scal(SQ5, 4.0));
  I rho = scal(sub(cst(3.0), SQ5), 0.5);
  /* contour quantities at nodes */
  I *R = malloc(N * sizeof(I)), *Z = malloc(N * sizeof(I)), *f = malloc(N * sizeof(I));
  for (int l = 0; l < N; l++) {
    R[l] = sqrti(add(cst(9.0), scal(C[l], 6.0)));
    Z[l] = mul(kap, S[l]);
    I s2 = sqr(S[l]);
    f[l] = mul(Cc, add(divi(scal(s2, 9.0), add(cst(9.0), scal(C[l], 6.0))), mul(sqr(kap), sqr(C[l]))));
  }
  /* Fourier coefficients f_n, n = 0..NF, and tails */
  const int NF = 90;
  I fn_[NF + 1];
  I qn = cst(1.0), q = neg(rho);
  for (int n = 0; n <= NF; n++) {
    if (n == 0) fn_[0] = mul(Cc, sub(add(cst(9.0 / 4.0), scal(sqr(kap), 0.5)), B));
    else {
      qn = mul(qn, q);
      I t = neg(mul(B, qn));
      if (n == 1) t = add(t, cst(-0.75));
      if (n == 2) t = add(t, scal(sqr(kap), 0.25));
      fn_[n] = mul(Cc, t);
    }
  }
  /* |f_n| <= C B rho^n for n >= 3; tail sums from NF+1 */
  double rhoN = 1.0; for (int n = 0; n <= NF; n++) rhoN *= rho.hi;  /* rho^(NF+1) upper */
  double geo = rhoN / (1.0 - rho.hi);
  double CB = mul(Cc, B).hi;
  double nn = NF + 1.0;
  double tailJ1 = CB * geo / (nn * nn - 1.0), tailJ2 = CB * geo / (nn * (nn * nn - 1.0)), tailJ0 = CB * geo / nn;
  I *Ssheet = malloc(N * sizeof(I));
  int ntar = j1 - j0;
  I *PFk[12];
  /* PF coils (displayed Table 41 witness); each value enlarged by +-5e-7 (display rounding) */
  double Rc[12] = {4.602983, 4.483465, 4.164391, 3.330009, 2.667416, 1.789539, 1.032051, 1.789539, 2.667416, 3.330009, 4.164391, 4.483465};
  double Zc[12] = {0, 0.891642, 1.697949, 1.934386, 1.939816, 1.815180, 0, -1.815180, -1.939816, -1.934386, -1.697949, -0.891642};
  double Ac[12] = {.4216, .4639, .3924, .112625, .07216, .494665, .5347, .494665, .07216, .112625, .3924, .4639};
  double Ic[12] = {0.950817, 0.785672, 0.345755, -0.031934, 0.009109, 0.512063, -0.727388, 0.512063, 0.009109, -0.031934, 0.345755, 0.785672};
  const double h = 5e-7 * (1 + 1e-9);
  FILE *out = fopen(argv[4], "w");
  for (int j = j0; j < j1; j++) {
    /* target quantities */
    I Rj = R[j], Zj = Z[j], sj = S[j], cj = C[j];
    I Rp = neg(divi(scal(sj, 3.0), Rj));
    I Rpp = sub(neg(divi(scal(cj, 3.0), Rj)), divi(scal(sqr(sj), 9.0), mul(Rj, sqr(Rj))));
    I s2 = add(sqr(Rp), mul(sqr(kap), sqr(cj)));
    I sabs = sqrti(s2);
    I c2pi = divi(MU, scal(PI, 2.0));
    I A0 = mul(c2pi, Rj);
    I A1 = mul(divi(MU, scal(PI, 4.0)), Rp);
    I A2 = mul(c2pi, add(sub(scal(Rpp, 0.25), divi(sqr(Rp), scal(Rj, 8.0))), divi(scal(s2, 3.0), scal(Rj, 16.0))));
    /* diagonal value log(8R/s): needs a logarithm of a node-dependent number; computed from the
       table-free identity log(8R/s) = log(8) + log(R) - log(s) is avoided: we enclose it with a
       short rigorous series below */
    I x = divi(scal(Rj, 8.0), sabs);  /* x in (1, 40) */
    /* log x = e*ln2 + 2 atanh(t), t=(y-1)/(y+1), y = x/2^e in [0.75,1.5] */
    int e = 0; I y = x; while (y.hi > 1.5) { y = scal(y, 0.5); e++; }
    I t = divi(sub(y, cst(1.0)), add(y, cst(1.0)));
    I t2 = sqr(t), pw = t, at = cst(0.0);
    for (int k = 0; k < 40; k++) { at = add(at, divi(pw, cst(2.0 * k + 1))); pw = mul(pw, t2); }
    double tm = fmax(fabs(t.lo), fabs(t.hi)); double tl = pow(tm, 81) / (81.0 * (1 - tm * tm)) * 1.01;
    at = add(at, mk(-tl, tl));
    I ln2 = mk(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
    I lx = add(scal(ln2, (double)e), scal(at, 2.0));
    I sum = mul(f[j], mul(A0, sub(lx, cst(2.0))));
    for (int l = 0; l < N; l++) {
      if (l == j) continue;
      int k = (l - j + N) % N;
      I G = green(Rj, Zj, R[l], Z[l]);
      I P2 = add(add(A0, mul(A1, S[k])), mul(scal(A2, 2.0), sub(cst(1.0), C[k])));
      sum = add(sum, mul(f[l], add(G, mul(P2, L[k]))));
    }
    sum = mul(sum, divi(scal(PI, 2.0), cst((double)N)));
    /* exact logarithmic parts */
    I J0 = cst(0.0), J1 = cst(0.0), J2 = cst(0.0);
    for (int n = 1; n <= NF; n++) {
      int idx = (int)(((long)n * j) % N);
      J0 = add(J0, divi(mul(fn_[n], C[idx]), cst((double)n)));
      if (n >= 2) {
        double d1 = (double)n * n - 1.0;
        J1 = add(J1, divi(mul(fn_[n], S[idx]), cst(d1)));
        J2 = add(J2, divi(mul(fn_[n], C[idx]), cst(n * d1)));
      }
    }
    J0 = add(J0, mk(-tailJ0, tailJ0));
    J1 = add(J1, mk(-tailJ1, tailJ1));
    J2 = add(J2, mk(-tailJ2, tailJ2));
    I twopi = scal(PI, 2.0);
    J0 = mul(twopi, J0);
    J1 = sub(mul(divi(mul(PI, fn_[1]), cst(2.0)), sj), mul(twopi, J1));
    J2 = sub(add(neg(mul(twopi, fn_[0])), mul(scal(mul(PI, fn_[1]), 3.0), cj)), mul(scal(PI, 4.0), J2));
    I Sj = add(sum, add(mul(A0, J0), add(mul(A1, J1), mul(A2, J2))));
    /* PF disks */
    I pf = cst(0.0);
    for (int kc = 0; kc < 12; kc++) {
      I rc = mk(Rc[kc] - h, Rc[kc] + h), zc = mk(Zc[kc] - h, Zc[kc] + h), ac = mk(Ac[kc] - h, Ac[kc] + h);
      I mean = cst(0.0);
      for (int i = 0; i < 16; i++) {
        I xi = scal(add(GLx[i], cst(1.0)), 0.5);
        I r = mul(ac, sqrti(xi));
        I ang = cst(0.0);
        for (int mm = 0; mm < 64; mm++) {
          int idx = mm * (N / 64);
          I Rs = add(rc, mul(r, C[idx])), Zs = add(zc, mul(r, S[idx]));
          ang = add(ang, green(Rj, Zj, Rs, Zs));
        }
        mean = add(mean, mul(scal(GLw[i], 0.5), divi(ang, cst(64.0))));
      }
      I cur = mk(Ic[kc] - h, Ic[kc] + h);
      pf = add(pf, mul(scal(cur, 1e6), mean));
      if (getenv("DBG")) fprintf(stderr, "coil %d mean [%.17g, %.17g]\n", kc, mean.lo, mean.hi);
    }
    I r = sub(pf, Sj);
    fprintf(out, "%d %a %a %a %a %a %a\n", j, r.lo, r.hi, Sj.lo, Sj.hi, pf.lo, pf.hi);
    fflush(out);  /* partial results survive an external deadline */
  }
  fclose(out);
  fprintf(stderr, "done %d..%d maxit %d\n", j0, j1, maxit);
  return 0;
}
