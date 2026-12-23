/* 032: exhaustive certified enumeration of the 4-objective frontier of the 60-task R10 instance (10 copies).
 *
 * Model (author's scheduler.py, verified in merge032.py with the author's own build/verify): machines CPU, GPU, NPU,
 * BUS, each exclusive; a copy of type tau is a DAG of <= 12 operations (bus transfers inserted by build); the
 * facility envelope is never binding (idle 12 W + sum of device caps = 102 W = envelope); memory is a static sum
 * per device (caps 640/480/400 MiB), error <= 30.  Vector v(sigma) = (12 T* + D, T*, T* + C, err).
 *
 * Proof structure (README.md):
 *  (a) type-dominance reduction 288 -> 108 types (export032.py): a dominated type can be replaced in every schedule;
 *  (b) every multiset sigma of 10 retained types is either PRUNED, because a verified feasible vector a of the pool
 *      satisfies a <= (12 L + D, L, L + C, err) for a lower bound L <= T*(sigma) (so v(sigma) is dominated by or equal
 *      to a), or SOLVED: T*(sigma) computed exactly (lower bound = makespan of a witness schedule), or OPEN;
 *      pruning at inner nodes uses, for every final error q, exact suffix minima of D and C (DP) and a load bound;
 *  (c) the certified frontier is the nondominated subset of the pool, provided no OPEN sigma remains.
 *
 * usage: enum032 enum  in.txt pool.txt shard nshards deadline_s out_prefix [prefix-file]
 *        enum032 exact in.txt pool.txt open.txt deadline_s nodelimit out_prefix
 *        enum032 probe in.txt pool.txt nprobes          (Knuth estimate of the tree size)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NT 300
#define MO 12
#define INF 1000000000
#define NC 10
#define NOP (NC * MO)
typedef struct { int D, C, err, mem[3], n, m[MO], p[MO], ne, ea[32], eb[32]; int head[MO], tail[MO], load[4], hmin[4], tmin[4], cp; int npred[MO], pred[MO][MO]; } Ty;
static Ty ty[NT]; static int nt, K, EB, CAP[3];
static int Dsuf[NT + 1][NC + 1][31], Csuf[NT + 1][NC + 1][31], mloadsuf[NT + 1][4], mmemsuf[NT + 1][3], gh[4], gt[4];
static double t0, DEADLINE; static int TIMEOUT = 0;
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
/* ---------------------------------------------------------------- pool of verified feasible vectors */
typedef struct { int E, T, c, err; } Vec;
static Vec *pool; static int npool, cpool;
#define TMAXP 400
/* stair[q][T]: Pareto staircase of (E, cost) over pool vectors with err <= q and T_a <= T; sorted by E ascending,
   cost strictly descending.  exists a <= (X, T, Y, q)  <=>  the last entry with E <= X has cost <= Y. */
typedef struct { int n, cap; int *E, *c; } Stair;
static Stair stair[31][TMAXP];
static void stair_build(void) {
  for (int q = 0; q <= 30; q++) for (int T = 0; T < TMAXP; T++) {
    Stair *s = &stair[q][T]; s->n = 0;
    /* collect candidates */
    int cnt = 0; for (int i = 0; i < npool; i++) if (pool[i].err <= q && pool[i].T <= T) cnt++;
    if (cnt > s->cap) { s->cap = cnt + 16; s->E = realloc(s->E, sizeof(int) * s->cap); s->c = realloc(s->c, sizeof(int) * s->cap); }
    int *e = s->E, *c = s->c, n = 0;
    for (int i = 0; i < npool; i++) if (pool[i].err <= q && pool[i].T <= T) { e[n] = pool[i].E; c[n] = pool[i].c; n++; }
    /* sort by E then cost (insertion sort is fine: pools are small) */
    for (int i = 1; i < n; i++) { int a = e[i], b = c[i], j = i - 1; while (j >= 0 && (e[j] > a || (e[j] == a && c[j] > b))) { e[j + 1] = e[j]; c[j + 1] = c[j]; j--; } e[j + 1] = a; c[j + 1] = b; }
    int m = 0; for (int i = 0; i < n; i++) if (m == 0 || c[i] < c[m - 1]) { e[m] = e[i]; c[m] = c[i]; m++; }
    s->n = m;
  }
}
static int dom_by_pool(int T, int X, int Y, int q) {   /* exists a in pool: a.T <= T, a.E <= X, a.cost <= Y, a.err <= q */
  if (T < 0) return 0; if (T >= TMAXP) T = TMAXP - 1; if (q > 30) q = 30; if (q < 0) return 0;
  Stair *s = &stair[q][T]; int lo = 0, hi = s->n - 1, k = -1;
  while (lo <= hi) { int mid = (lo + hi) / 2; if (s->E[mid] <= X) { k = mid; lo = mid + 1; } else hi = mid - 1; }
  return k >= 0 && s->c[k] <= Y;
}
static int vec_dom(int T, int D, int C, int err) { return dom_by_pool(T, 12 * T + D, T + C, err); }
static int pool_add(Vec v) {     /* returns 1 if v is new and not dominated-or-equal */
  if (dom_by_pool(v.T, v.E, v.c, v.err)) return 0;
  if (npool == cpool) { cpool = 2 * cpool + 64; pool = realloc(pool, sizeof(Vec) * cpool); }
  pool[npool++] = v; stair_build(); return 1;
}
/* ---------------------------------------------------------------- types */
static void prep(Ty *t) {
  int indeg[MO] = {0}, ord[MO], no = 0, st[MO], sp = 0;
  for (int i = 0; i < t->n; i++) t->npred[i] = 0;
  for (int e = 0; e < t->ne; e++) { indeg[t->eb[e]]++; t->pred[t->eb[e]][t->npred[t->eb[e]]++] = t->ea[e]; }
  for (int i = 0; i < t->n; i++) if (!indeg[i]) st[sp++] = i;
  while (sp) { int v = st[--sp]; ord[no++] = v; for (int e = 0; e < t->ne; e++) if (t->ea[e] == v && !--indeg[t->eb[e]]) st[sp++] = t->eb[e]; }
  if (no != t->n) { fprintf(stderr, "cycle\n"); exit(1); }
  for (int i = 0; i < t->n; i++) { t->head[i] = 0; t->tail[i] = 0; }
  for (int k = 0; k < no; k++) { int v = ord[k]; for (int e = 0; e < t->ne; e++) if (t->ea[e] == v) { int w = t->eb[e]; if (t->head[v] + t->p[v] > t->head[w]) t->head[w] = t->head[v] + t->p[v]; } }
  for (int k = no - 1; k >= 0; k--) { int v = ord[k]; for (int e = 0; e < t->ne; e++) if (t->ea[e] == v) { int w = t->eb[e]; if (t->p[w] + t->tail[w] > t->tail[v]) t->tail[v] = t->p[w] + t->tail[w]; } }
  t->cp = 0;
  for (int m = 0; m < 4; m++) { t->load[m] = 0; t->hmin[m] = INF; t->tmin[m] = INF; }
  for (int i = 0; i < t->n; i++) { int m = t->m[i]; t->load[m] += t->p[i]; if (t->head[i] < t->hmin[m]) t->hmin[m] = t->head[i]; if (t->tail[i] < t->tmin[m]) t->tmin[m] = t->tail[i];
    if (t->head[i] + t->p[i] + t->tail[i] > t->cp) t->cp = t->head[i] + t->p[i] + t->tail[i]; }
}
/* ---------------------------------------------------------------- one-machine preemptive bound (Jackson) */
typedef struct { int r, p, q; } Job;
static int jps(Job *j, int n) {
  int rem[NOP], done = 0, t = 0, best = 0; for (int i = 0; i < n; i++) rem[i] = j[i].p;
  while (done < n) {
    int k = -1; for (int i = 0; i < n; i++) if (rem[i] > 0 && j[i].r <= t && (k < 0 || j[i].q > j[k].q)) k = i;
    if (k < 0) { int nx = INF; for (int i = 0; i < n; i++) if (rem[i] > 0 && j[i].r < nx) nx = j[i].r; t = nx; continue; }
    int nxt = t + rem[k]; for (int i = 0; i < n; i++) if (rem[i] > 0 && j[i].r > t && j[i].r < nxt && j[i].q > j[k].q) nxt = j[i].r;
    rem[k] -= nxt - t; t = nxt; if (!rem[k]) { done++; if (t + j[k].q > best) best = t + j[k].q; }
  }
  return best;
}
/* ---------------------------------------------------------------- full instance of a multiset */
static int sel[NC];
typedef struct { int n, m[NOP], p[NOP], head[NOP], tail[NOP], copy[NOP], op[NOP], npred[NOP], pred[NOP][MO], nsucc[NOP], succ[NOP][MO], first[NOP]; } Inst;
static void build_inst(Inst *I) {
  I->n = 0; int base[NC];
  for (int c = 0; c < K; c++) {
    Ty *t = &ty[sel[c]]; base[c] = I->n;
    for (int i = 0; i < t->n; i++) { int k = I->n++; I->m[k] = t->m[i]; I->p[k] = t->p[i]; I->head[k] = t->head[i]; I->tail[k] = t->tail[i]; I->copy[k] = c; I->op[k] = i; I->npred[k] = 0; I->nsucc[k] = 0; I->first[k] = (i == 0); }
    for (int e = 0; e < t->ne; e++) { int a = base[c] + t->ea[e], b = base[c] + t->eb[e]; I->pred[b][I->npred[b]++] = a; I->succ[a][I->nsucc[a]++] = b; }
  }
}
static int inst_lb(Inst *I, int *rel, int *mfree, int *done) {   /* JPS per machine on unscheduled ops (heads rel) */
  int lb = 0;
  for (int m = 0; m < 4; m++) {
    Job J[NOP]; int n = 0;
    for (int k = 0; k < I->n; k++) if (!done[k] && I->m[k] == m) { J[n].r = rel[k] > mfree[m] ? rel[k] : mfree[m]; J[n].p = I->p[k]; J[n].q = I->tail[k]; n++; }
    if (n) { int b = jps(J, n); if (b > lb) lb = b; }
  }
  for (int k = 0; k < I->n; k++) if (!done[k] && rel[k] + I->p[k] + I->tail[k] > lb) lb = rel[k] + I->p[k] + I->tail[k];
  return lb;
}
static int root_lb(Inst *I) { int rel[NOP], mf[4] = {0}, dn[NOP]; for (int k = 0; k < I->n; k++) { rel[k] = I->head[k]; dn[k] = 0; } return inst_lb(I, rel, mf, dn); }
/* list scheduling (non-delay), priority = key[k] (larger first); returns makespan, start times in s */
static int list_sched(Inst *I, const double *key, int *s) {
  int np[NOP], fin[NOP], rdy[NOP], mf[4] = {0}, left = I->n;
  for (int k = 0; k < I->n; k++) { np[k] = I->npred[k]; rdy[k] = 0; fin[k] = -1; }
  int t = 0, mk = 0;
  /* event simulation */
  int started[NOP]; for (int k = 0; k < I->n; k++) started[k] = 0;
  while (left) {
    int any = 0;
    for (int m = 0; m < 4; m++) {
      if (mf[m] > t) continue;
      int best = -1; for (int k = 0; k < I->n; k++) if (!started[k] && I->m[k] == m && np[k] == 0 && rdy[k] <= t && (best < 0 || key[k] > key[best])) best = k;
      if (best >= 0) { started[best] = 1; s[best] = t; fin[best] = t + I->p[best]; mf[m] = fin[best]; left--; any = 1; if (fin[best] > mk) mk = fin[best];
        for (int j = 0; j < I->nsucc[best]; j++) { int w = I->succ[best][j]; np[w]--; if (fin[best] > rdy[w]) rdy[w] = fin[best]; } }
    }
    if (!left) break;
    /* np counts are decremented at start, so readiness is governed by rdy (= max finish of preds) */
    int nx = INF; for (int m = 0; m < 4; m++) if (mf[m] > t && mf[m] < nx) nx = mf[m];
    for (int k = 0; k < I->n; k++) if (!started[k] && np[k] == 0 && rdy[k] > t && rdy[k] < nx) nx = rdy[k];
    if (!any && nx == INF) { fprintf(stderr, "list_sched stuck\n"); exit(3); }
    if (nx != INF && nx > t) t = nx; else if (!any) t++;
  }
  return mk;
}
static unsigned long long rs = 0x9E3779B97F4A7C15ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
/* Giffler-Thompson decoding of a priority vector into an active schedule */
static int gt_decode(Inst *I, const double *key, int *s) {
  int done[NOP] = {0}, fin[NOP], mf[4] = {0}, nd = 0, npd[NOP], rdy[NOP], mk = 0;
  for (int k = 0; k < I->n; k++) { npd[k] = I->npred[k]; rdy[k] = 0; }
  while (nd < I->n) {
    int star = -1, ect = INF;
    for (int k = 0; k < I->n; k++) if (!done[k] && npd[k] == 0) { int e = rdy[k] > mf[I->m[k]] ? rdy[k] : mf[I->m[k]]; if (e + I->p[k] < ect) { ect = e + I->p[k]; star = k; } }
    int M = I->m[star], pick = -1;
    for (int k = 0; k < I->n; k++) if (!done[k] && npd[k] == 0 && I->m[k] == M) { int e = rdy[k] > mf[M] ? rdy[k] : mf[M]; if (e < ect && (pick < 0 || key[k] > key[pick])) pick = k; }
    int e = rdy[pick] > mf[M] ? rdy[pick] : mf[M];
    done[pick] = 1; nd++; s[pick] = e; fin[pick] = e + I->p[pick]; mf[M] = fin[pick]; if (fin[pick] > mk) mk = fin[pick];
    for (int j = 0; j < I->nsucc[pick]; j++) { int w = I->succ[pick][j]; npd[w]--; if (fin[pick] > rdy[w]) rdy[w] = fin[pick]; }
  }
  return mk;
}
static int SA_ITERS = 600;
/* upper bound: list schedules + GT decoding with a short local search on the priorities; stops early at lb */
static int ub_sched(Inst *I, int *best_s, int tries, int lb) {
  double key[NOP]; int s[NOP], best = INF;
  for (int r = 0; r < tries && best > lb; r++) {
    for (int k = 0; k < I->n; k++) {
      double base = (r % 3 == 0) ? I->tail[k] + I->p[k] : (r % 3 == 1) ? I->tail[k] : I->tail[k] + I->p[k] - 0.01 * I->head[k];
      key[k] = base + (r ? 3.0 * urand() : 0) - 1e-6 * k;
    }
    int mk = list_sched(I, key, s);
    if (mk < best) { best = mk; memcpy(best_s, s, sizeof(int) * I->n); }
    mk = gt_decode(I, key, s);
    if (mk < best) { best = mk; memcpy(best_s, s, sizeof(int) * I->n); }
  }
  /* local search on GT priorities */
  for (int k = 0; k < I->n; k++) key[k] = I->tail[k] + I->p[k] - 1e-6 * k;
  int cur = gt_decode(I, key, s);
  for (int it = 0; it < SA_ITERS && best > lb; it++) {
    int k = (int)(urand() * I->n); double old = key[k];
    key[k] += 16.0 * (urand() - 0.5);
    int mk = gt_decode(I, key, s);
    if (mk <= cur) { cur = mk; if (mk < best) { best = mk; memcpy(best_s, s, sizeof(int) * I->n); } }
    else key[k] = old;
  }
  return best;
}
/* ---------------------------------------------------------------- exact makespan: DFS over active schedules (GT) */
static long BBN, BBLIM; static int BBBEST, BBS[NOP], BBCUR[NOP];
static void bb(Inst *I, int *done, int *fin, int *mfree, int ndone, int curmk) {
  if (BBN++ > BBLIM) return;
  if (ndone == I->n) { if (curmk < BBBEST) { BBBEST = curmk; memcpy(BBS, BBCUR, sizeof(int) * I->n); } return; }
  int rel[NOP];
  /* heads of unscheduled ops from scheduled finishes (forward propagation in index order = topological per copy?) */
  for (int k = 0; k < I->n; k++) if (!done[k]) { int r = I->head[k]; rel[k] = r; }
  for (int pass = 0; pass < 2; pass++)
    for (int k = 0; k < I->n; k++) if (!done[k]) for (int j = 0; j < I->npred[k]; j++) { int a = I->pred[k][j]; int f = done[a] ? fin[a] : rel[a] + I->p[a]; if (f > rel[k]) rel[k] = f; }
  int lb = inst_lb(I, rel, mfree, done); if (curmk > lb) lb = curmk;
  if (lb >= BBBEST) return;
  /* GT: among schedulable ops (all preds done) find min earliest completion */
  int est[NOP], star = -1, ect = INF;
  for (int k = 0; k < I->n; k++) if (!done[k]) {
    int ok = 1, e = mfree[I->m[k]]; for (int j = 0; j < I->npred[k]; j++) { int a = I->pred[k][j]; if (!done[a]) { ok = 0; break; } if (fin[a] > e) e = fin[a]; }
    est[k] = ok ? e : -1;
    if (ok && e + I->p[k] < ect) { ect = e + I->p[k]; star = k; }
  }
  int M = I->m[star];
  int cand[NOP], nc = 0;
  for (int k = 0; k < I->n; k++) if (!done[k] && est[k] >= 0 && I->m[k] == M && est[k] < ect) {
    /* symmetry: identical copies take their first op in copy order */
    if (I->first[k]) { int c = I->copy[k], skip = 0; for (int k2 = 0; k2 < I->n; k2++) if (I->first[k2] && !done[k2] && I->copy[k2] < c && sel[I->copy[k2]] == sel[c]) { skip = 1; break; } if (skip) continue; }
    cand[nc++] = k;
  }
  /* order: larger tail first */
  for (int i = 1; i < nc; i++) { int x = cand[i], j = i - 1; while (j >= 0 && I->tail[cand[j]] + I->p[cand[j]] < I->tail[x] + I->p[x]) { cand[j + 1] = cand[j]; j--; } cand[j + 1] = x; }
  for (int i = 0; i < nc; i++) {
    int k = cand[i]; int old = mfree[M];
    done[k] = 1; BBCUR[k] = est[k]; fin[k] = est[k] + I->p[k]; mfree[M] = fin[k];
    bb(I, done, fin, mfree, ndone + 1, curmk > fin[k] ? curmk : fin[k]);
    done[k] = 0; mfree[M] = old;
    if (BBBEST <= lb) return;
  }
}
/* returns 1 if exact (BBBEST optimal), 0 if node limit hit */
static int exact_mk(Inst *I, int ub, int *ubs, long lim) {
  int done[NOP] = {0}, fin[NOP], mf[4] = {0};
  BBN = 0; BBLIM = lim; BBBEST = ub; memcpy(BBS, ubs, sizeof(int) * I->n);
  bb(I, done, fin, mf, 0, 0);
  return BBN <= BBLIM;
}
/* ---------------------------------------------------------------- output */
static FILE *fpool, *fopen_, *fstat_;
static void emit_pool(Vec v, Inst *I, int *s) {
  fprintf(fpool, "%d %d %d %d |", v.E, v.T, v.c, v.err);
  for (int c = 0; c < K; c++) fprintf(fpool, " %d", sel[c]);
  fprintf(fpool, " |"); for (int k = 0; k < I->n; k++) fprintf(fpool, " %d", s[k]); fprintf(fpool, "\n");
}
static long long NODES, LEAVES, PR_AGG, PR_JPS, SOLVED, OPEN, NEWPOOL;
static int EXACT_AT_LEAF = 0; static long LEAF_NODELIM = 20000;
static void leaf(int D, int C, int err, int lbagg) {
  LEAVES++;
  if ((LEAVES & 15) == 0 && now() - t0 > DEADLINE) TIMEOUT = 1;
  if (vec_dom(lbagg, D, C, err)) { PR_AGG++; return; }
  Inst I; build_inst(&I);
  int lb = root_lb(&I); if (lbagg > lb) lb = lbagg;
  if (vec_dom(lb, D, C, err)) { PR_JPS++; return; }
  int s[NOP]; int ub = ub_sched(&I, s, 6, lb);
  if (ub > lb && EXACT_AT_LEAF) { if (exact_mk(&I, ub, s, LEAF_NODELIM)) { lb = BBBEST; } if (BBBEST < ub) { ub = BBBEST; memcpy(s, BBS, sizeof(int) * I.n); } }
  Vec v = { 12 * ub + D, ub, ub + C, err };
  if (pool_add(v)) { emit_pool(v, &I, s); NEWPOOL++; }
  if (ub == lb) { SOLVED++; return; }
  if (vec_dom(lb, D, C, err)) { PR_JPS++; return; }
  OPEN++;
  fprintf(fopen_, "%d %d", lb, ub); for (int c = 0; c < K; c++) fprintf(fopen_, " %d", sel[c]); fprintf(fopen_, "\n");
}
static int PROBE = 0; static double W = 1, EST[4];
static void dfs(int k, int i, int D, int C, int err, int *mem, int *load, int cpmax, int *hm, int *tm) {
  NODES++; if (PROBE) EST[0] += W;
  if ((NODES & 255) == 0 && now() - t0 > DEADLINE) TIMEOUT = 1;
  if (TIMEOUT) return;
  int r = K - k;
  if (r == 0) {
    int lb = cpmax; for (int m = 0; m < 4; m++) if (load[m]) { int b = hm[m] + load[m] + tm[m]; if (b > lb) lb = b; }
    if (PROBE) { EST[1] += W; if (!vec_dom(lb, D, C, err)) EST[2] += W; return; }
    leaf(D, C, err, lb); return;
  }
  int kids[NT], nk = 0;
  for (int j = i; j < nt; j++) {
    Ty *t = &ty[j];
    int e2 = err + t->err; if (e2 > EB) continue;
    int m2[3], ok = 1; for (int d = 0; d < 3; d++) { if (mem[d] + t->mem[d] + (r - 1) * mmemsuf[j][d] > CAP[d]) ok = 0; m2[d] = mem[d] + t->mem[d]; }
    if (!ok) continue;
    int l2[4], h2[4], t2[4]; for (int m = 0; m < 4; m++) { l2[m] = load[m] + t->load[m]; h2[m] = hm[m] < t->hmin[m] ? hm[m] : t->hmin[m]; t2[m] = tm[m] < t->tmin[m] ? tm[m] : t->tmin[m]; }
    int cp2 = cpmax > t->cp ? cpmax : t->cp;
    int Tlo = cp2; for (int m = 0; m < 4; m++) { int L = l2[m] + (r - 1) * mloadsuf[j][m]; if (L) { int hh = h2[m] < gh[m] ? h2[m] : gh[m], tt = t2[m] < gt[m] ? t2[m] : gt[m]; if (r - 1 == 0) { hh = h2[m]; tt = t2[m]; } if (hh + L + tt > Tlo) Tlo = hh + L + tt; } }
    int D2 = D + t->D, C2 = C + t->C, pr = 1;
    for (int q = e2; q <= EB && pr; q++) {
      int dd = Dsuf[j][r - 1][q - e2], cc = Csuf[j][r - 1][q - e2];
      if (dd >= INF) continue;
      if (!vec_dom(Tlo, D2 + dd, C2 + cc, q)) pr = 0;
    }
    if (pr) continue;
    if (PROBE) { kids[nk++] = j; continue; }
    sel[k] = j;
    dfs(k + 1, j, D2, C2, e2, m2, l2, cp2, h2, t2);
    if (TIMEOUT) return;
  }
  if (PROBE && nk) {
    int j = kids[(int)(urand() * nk)]; W *= nk; Ty *t = &ty[j];
    int m2[3], l2[4], h2[4], t2[4]; for (int d = 0; d < 3; d++) m2[d] = mem[d] + t->mem[d];
    for (int m = 0; m < 4; m++) { l2[m] = load[m] + t->load[m]; h2[m] = hm[m] < t->hmin[m] ? hm[m] : t->hmin[m]; t2[m] = tm[m] < t->tmin[m] ? tm[m] : t->tmin[m]; }
    sel[k] = j; dfs(k + 1, j, D + t->D, C + t->C, err + t->err, m2, l2, cpmax > t->cp ? cpmax : t->cp, h2, t2);
  }
}
/* start the DFS below a fixed prefix (non-decreasing type indices) */
static int run_prefix(int *pre, int np) {
  int D = 0, C = 0, err = 0, mem[3] = {0}, load[4] = {0}, hm[4], tm[4], cp = 0;
  for (int m = 0; m < 4; m++) { hm[m] = INF; tm[m] = INF; }
  for (int a = 0; a < np; a++) {
    if (a && pre[a] < pre[a - 1]) return 0;
    Ty *t = &ty[pre[a]]; sel[a] = pre[a];
    D += t->D; C += t->C; err += t->err; for (int d = 0; d < 3; d++) mem[d] += t->mem[d];
    for (int m = 0; m < 4; m++) { load[m] += t->load[m]; if (t->hmin[m] < hm[m]) hm[m] = t->hmin[m]; if (t->tmin[m] < tm[m]) tm[m] = t->tmin[m]; }
    if (t->cp > cp) cp = t->cp;
  }
  if (err > EB) return 1;
  for (int d = 0; d < 3; d++) if (mem[d] + (K - np) * mmemsuf[pre[np - 1]][d] > CAP[d]) return 1;
  dfs(np, pre[np - 1], D, C, err, mem, load, cp, hm, tm);
  return !TIMEOUT;
}
static void read_input(const char *fn, const char *poolfn) {
  FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(2); }
  if (fscanf(f, "%d", &nt) != 1 || nt > NT) exit(2);
  for (int i = 0; i < nt; i++) { Ty *t = &ty[i]; if (fscanf(f, "%d %d %d %d %d %d %d", &t->D, &t->C, &t->err, &t->mem[0], &t->mem[1], &t->mem[2], &t->n) != 7 || t->n > MO) exit(2);
    for (int k = 0; k < t->n; k++) if (fscanf(f, "%d %d", &t->m[k], &t->p[k]) != 2) exit(2);
    if (fscanf(f, "%d", &t->ne) != 1 || t->ne > 32) exit(2); for (int e = 0; e < t->ne; e++) if (fscanf(f, "%d %d", &t->ea[e], &t->eb[e]) != 2) exit(2); prep(t); }
  int na; if (fscanf(f, "%d", &na) != 1) exit(2);
  for (int i = 0; i < na; i++) { Vec v; if (fscanf(f, "%d %d %d %d", &v.E, &v.T, &v.c, &v.err) != 4) exit(2); if (npool == cpool) { cpool = 2 * cpool + 64; pool = realloc(pool, sizeof(Vec) * cpool); } pool[npool++] = v; }
  if (fscanf(f, "%d %d %d %d %d", &K, &EB, &CAP[0], &CAP[1], &CAP[2]) != 5 || K != NC) exit(2);
  fclose(f);
  if (poolfn && strcmp(poolfn, "-")) {   /* extra verified vectors: lines "E T cost err ..." */
    FILE *g = fopen(poolfn, "r"); char line[8192];
    while (g && fgets(line, sizeof line, g)) { Vec v; if (sscanf(line, "%d %d %d %d", &v.E, &v.T, &v.c, &v.err) == 4) { if (npool == cpool) { cpool = 2 * cpool + 64; pool = realloc(pool, sizeof(Vec) * cpool); } pool[npool++] = v; } }
    if (g) fclose(g);
  }
  stair_build();
  for (int m = 0; m < 4; m++) { gh[m] = INF; gt[m] = INF; for (int i = 0; i < nt; i++) { if (ty[i].hmin[m] < gh[m]) gh[m] = ty[i].hmin[m]; if (ty[i].tmin[m] < gt[m]) gt[m] = ty[i].tmin[m]; } }
  for (int i = nt; i >= 0; i--) {
    for (int r = 0; r <= NC; r++) for (int e = 0; e <= 30; e++) { Dsuf[i][r][e] = INF; Csuf[i][r][e] = INF; }
    Dsuf[i][0][0] = 0; Csuf[i][0][0] = 0;
    if (i < nt) for (int r = 1; r <= NC; r++) for (int e = 0; e <= 30; e++) {
      int bd = Dsuf[i + 1][r][e], bc = Csuf[i + 1][r][e];
      if (e >= ty[i].err && Dsuf[i][r - 1][e - ty[i].err] < INF) { int v = Dsuf[i][r - 1][e - ty[i].err] + ty[i].D; if (v < bd) bd = v; }
      if (e >= ty[i].err && Csuf[i][r - 1][e - ty[i].err] < INF) { int v = Csuf[i][r - 1][e - ty[i].err] + ty[i].C; if (v < bc) bc = v; }
      Dsuf[i][r][e] = bd; Csuf[i][r][e] = bc;
    }
    for (int m = 0; m < 4; m++) { mloadsuf[i][m] = INF; for (int j = i; j < nt; j++) if (ty[j].load[m] < mloadsuf[i][m]) mloadsuf[i][m] = ty[j].load[m]; if (i == nt) mloadsuf[i][m] = 0; }
    for (int d = 0; d < 3; d++) { mmemsuf[i][d] = INF; for (int j = i; j < nt; j++) if (ty[j].mem[d] < mmemsuf[i][d]) mmemsuf[i][d] = ty[j].mem[d]; if (i == nt) mmemsuf[i][d] = 0; }
  }
}
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "see header\n"); return 2; }
  t0 = now();
  read_input(argv[2], argv[3]);
  if (getenv("EXACT_AT_LEAF")) { EXACT_AT_LEAF = 1; LEAF_NODELIM = atol(getenv("EXACT_AT_LEAF")); }
  if (!strcmp(argv[1], "probe")) {
    int P = atoi(argv[4]); PROBE = 1; DEADLINE = 1e9;
    int mem[3] = {0}, load[4] = {0}, hm[4], tm[4]; for (int m = 0; m < 4; m++) { hm[m] = INF; tm[m] = INF; }
    for (int p = 0; p < P; p++) { W = 1; dfs(0, 0, 0, 0, 0, mem, load, 0, hm, tm); }
    printf("estimate: nodes %.4g leaves %.4g leaves_not_dominated_by_agg_bound %.4g (pool %d)\n", EST[0] / P, EST[1] / P, EST[2] / P, npool);
    return 0;
  }
  char fn[512];
  if (!strcmp(argv[1], "enum")) {
    int shard = atoi(argv[4]), nsh = atoi(argv[5]); DEADLINE = atof(argv[6]);
    snprintf(fn, sizeof fn, "%s.pool", argv[7]); fpool = fopen(fn, "w");
    snprintf(fn, sizeof fn, "%s.open", argv[7]); fopen_ = fopen(fn, "w");
    snprintf(fn, sizeof fn, "%s.stat", argv[7]); fstat_ = fopen(fn, "w");
    /* prefixes: from a file (one prefix per line: n t1 .. tn) or all pairs (i <= j), shard = index % nsh */
    int pre[NC], np, idx = 0, unfinished = 0; long long nprefix = 0;
    FILE *pf = argc > 8 ? fopen(argv[8], "r") : NULL;
    for (int i = 0; ; ) {
      if (pf) { if (fscanf(pf, "%d", &np) != 1) break; for (int a = 0; a < np; a++) if (fscanf(pf, "%d", &pre[a]) != 1) exit(2); }
      else { static int a = 0, b = 0; if (a >= nt) break; pre[0] = a; pre[1] = b; np = 2; if (++b >= nt) { a++; b = a; } i++; }
      if (idx++ % nsh != shard) continue;
      nprefix++;
      if (TIMEOUT || now() - t0 > DEADLINE) { TIMEOUT = 1; unfinished++; fprintf(fstat_, "NOTSTARTED %d", np); for (int a = 0; a < np; a++) fprintf(fstat_, " %d", pre[a]); fprintf(fstat_, "\n"); continue; }
      int ok = run_prefix(pre, np);
      if (!ok) { unfinished++; fprintf(fstat_, "UNFINISHED %d", np); for (int a = 0; a < np; a++) fprintf(fstat_, " %d", pre[a]); fprintf(fstat_, "\n"); TIMEOUT = 1; }
      else { fprintf(fstat_, "DONE %d", np); for (int a = 0; a < np; a++) fprintf(fstat_, " %d", pre[a]); fprintf(fstat_, "\n"); }
    }
    fprintf(fstat_, "SUMMARY prefixes %lld unfinished %d nodes %lld leaves %lld pruned_agg %lld pruned_jps %lld solved %lld open %lld newpool %lld seconds %.1f\n",
            nprefix, unfinished, NODES, LEAVES, PR_AGG, PR_JPS, SOLVED, OPEN, NEWPOOL, now() - t0);
    printf("prefixes %lld unfinished %d nodes %lld leaves %lld pruned_agg %lld pruned_jps %lld solved %lld open %lld newpool %lld seconds %.1f\n",
           nprefix, unfinished, NODES, LEAVES, PR_AGG, PR_JPS, SOLVED, OPEN, NEWPOOL, now() - t0);
    fclose(fpool); fclose(fopen_); fclose(fstat_);
    return 0;
  }
  if (!strcmp(argv[1], "exact")) {   /* open file lines: lb ub t1..t10 ; resolve by exact B&B */
    FILE *of = fopen(argv[4], "r"); DEADLINE = atof(argv[5]); long lim = atol(argv[6]);
    snprintf(fn, sizeof fn, "%s.pool", argv[7]); fpool = fopen(fn, "w");
    snprintf(fn, sizeof fn, "%s.open", argv[7]); fopen_ = fopen(fn, "w");
    int lb, ub, nres = 0, nopen = 0, npr = 0;
    while (fscanf(of, "%d %d", &lb, &ub) == 2) {
      int D = 0, C = 0, err = 0; for (int c = 0; c < K; c++) { if (fscanf(of, "%d", &sel[c]) != 1) exit(2); D += ty[sel[c]].D; C += ty[sel[c]].C; err += ty[sel[c]].err; }
      if (vec_dom(lb, D, C, err)) { npr++; continue; }
      Inst I; build_inst(&I); int s[NOP]; int lb0 = root_lb(&I); if (lb > lb0) lb0 = lb; SA_ITERS = getenv("SA_EXACT") ? atoi(getenv("SA_EXACT")) : 20000; int u = ub_sched(&I, s, 32, lb0);
      int ex = 0;
      if (now() - t0 < DEADLINE) ex = exact_mk(&I, u, s, lim);
      int newub = BBBEST < u ? BBBEST : u; int *ss = BBBEST < u ? BBS : s;
      Vec v = { 12 * newub + D, newub, newub + C, err };
      if (pool_add(v)) emit_pool(v, &I, ss);
      if (ex) { nres++; continue; }
      if (vec_dom(lb, D, C, err)) { npr++; continue; }
      nopen++; fprintf(fopen_, "%d %d", lb, newub); for (int c = 0; c < K; c++) fprintf(fopen_, " %d", sel[c]); fprintf(fopen_, "\n");
    }
    printf("exact: resolved %d pruned %d still_open %d seconds %.1f\n", nres, npr, nopen, now() - t0);
    fclose(fpool); fclose(fopen_);
    return 0;
  }
  return 2;
}
