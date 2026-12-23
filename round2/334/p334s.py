#!/usr/bin/env python3
"""334: optimise the open-ellipsoid partition and the body size for the R05 dense first-exit barrier of
Theorem 28.1 (open-vacuum setting), every hypothesis certified, as in round 1 (p334.py), with a richer family:

  body  : prolate spheroid, semi-axes (a, a, m a), J constant, e along the long axis (as round 1);
  cells : non-uniform slabs [z1, z2] (rational endpoints); each slab is either
          'wedge n'  : n equal angular sectors (n = 1 .. 12), or
          'core k r' : a central regular k-gon prism of circumradius rho = r * (min slab radius), r in (0,1],
                       plus k 'petals' (disk  wedge  outside the polygon edge), k = 3 .. 12.
          Every cell is the ellipsoid intersected with half-spaces, hence convex.
  Neumann gap  : lambda_1 >= pi^2/diam^2 (Payne-Weinberger, Bebendorf's correction; convex cells).
  diameters    : wedge n: d_planar^2 = 4R^2 (n<=2), 3R^2 (n=3), 2R^2 (n=4), 4R^2 sin^2(pi/5) (n=5), R^2 (n>=6);
                 core: 4 rho^2;  petal: (R - rho cos(pi/k))^2 + 4 R^2 sin^2(pi/k)  (the petal lies in that
                 radial x tangential rectangle);  diam^2 <= d_planar^2 + h^2,  R = max radius in the slab.
  volumes      : slab pi a^2 [(z2-z1) - (z2^3-z1^3)/(3c^2)]; core (k/2) rho^2 sin(2 pi/k) h (needs rho <= min radius);
                 petal (slab - core)/k; wedge slab/n.  Lower bounds for V, upper bounds for diam.
  C_i = min(K, A lambda_i) > Z = J (b + N_z J)/(2 mu0),  B = min_i V_i (C_i - Z)^2 / C_i.
Constants as round 1: A = 10 pJ/m, K = 12 MJ/m^3, J = 1.1 T, b = 1 T, mu0 > 1.2566370e-6, N_z exact series + tail.

Search (floating point, a dynamic programme over a z-grid from the tip to the equator, bisection on B) only
PROPOSES a partition; acceptance is an exact-rational re-evaluation (Fractions, pi and sin/cos enclosed).
  p334s.py shard <idx> <nshards> <out.json>    bodies (a, m) of the grid with index = idx mod nshards
  p334s.py merge <dir>                          best certified partition; exit 0 iff it beats round 1 (0.399086 eV)"""
import sys, json, math, time, os
from fractions import Fraction as F
import numpy as np

A = F(10, 10 ** 12); K = F(12 * 10 ** 6); J = F(11, 10); b = F(1)
MU0_LO = F(12566370, 10 ** 13); PI_LO = F(314159265358979, 10 ** 14); PI_HI = F(314159265358980, 10 ** 14)
EV = F(1602176634, 10 ** 28); NM = F(1, 10 ** 9)
ROUND1 = 0.399086


def nz_upper(m):
    e2 = 1 - F(1, m * m); s = F(0); t = F(1); Kt = 400
    for k in range(1, Kt + 1): t *= e2; s += t / (2 * k + 1)
    return (s + t * e2 / ((2 * Kt + 3) * (1 - e2))) / (m * m - 1)


def sin_bounds(x_lo, x_hi):
    """rational enclosure of sin on [x_lo, x_hi] subset of [0, pi/2] (monotone): alternating Taylor series."""
    def lo_(x):  # sin x >= x - x^3/6 + x^5/120 - x^7/5040
        return x - x ** 3 / 6 + x ** 5 / 120 - x ** 7 / 5040
    def hi_(x):  # sin x <= x - x^3/6 + x^5/120
        return x - x ** 3 / 6 + x ** 5 / 120
    return lo_(x_lo), min(F(1), hi_(x_hi))


def cos_bounds(x_lo, x_hi):
    def lo_(x): return 1 - x ** 2 / 2 + x ** 4 / 24 - x ** 6 / 720
    def hi_(x): return 1 - x ** 2 / 2 + x ** 4 / 24
    return lo_(x_hi), hi_(x_lo)


# exact rational helpers for the planar diameters / areas (all angles pi/k, 2 pi/k <= pi/2 for k >= 4; k = 3 special)
def trig(k):
    s_lo, s_hi = sin_bounds(PI_LO / k, PI_HI / k)              # sin(pi/k), k >= 2
    c_lo, c_hi = cos_bounds(PI_LO / k, PI_HI / k)
    if k >= 4: s2_lo, _ = sin_bounds(2 * PI_LO / k, 2 * PI_HI / k)
    else: s2_lo = F(866025, 10 ** 6)                            # sin(2pi/3) = sqrt3/2 > 0.866025
    if k >= 4: _, s2_hi = sin_bounds(2 * PI_LO / k, 2 * PI_HI / k)
    else: s2_hi = F(866026, 10 ** 6)
    return dict(s_lo=s_lo, s_hi=s_hi, c_lo=c_lo, c_hi=c_hi, s2_lo=s2_lo, s2_hi=s2_hi)


TRIG = {k: trig(k) for k in range(3, 13)}
SIN2_36_HI = F(3455, 10000)


def wedge_dp2(n, R2):
    if n <= 2: return 4 * R2
    if n == 3: return 3 * R2
    if n == 4: return 2 * R2
    if n == 5: return 4 * R2 * SIN2_36_HI
    return R2


class Body:
    def __init__(s, a, m):
        s.a = a; s.m = m; s.c = m * a; s.Nz = nz_upper(m); s.Z = J * (b + s.Nz * J) / (2 * MU0_LO)
    def term(s, V, d2):
        lam = PI_LO ** 2 / d2; Ci = min(K, A * lam)
        if Ci <= s.Z: return None
        return V * (Ci - s.Z) ** 2 / Ci
    def slab(s, z1, z2, cfg):
        """exact lower bound of the smallest cell term of slab [z1,z2] (0 <= z1 < z2 <= c or symmetric), cfg."""
        a, c = s.a, s.c; h = z2 - z1
        zmin2 = 0 if z1 <= 0 <= z2 else min(z1 * z1, z2 * z2); zmax2 = max(z1 * z1, z2 * z2)
        R2 = a * a * (1 - zmin2 / (c * c)); r2min = a * a * (1 - zmax2 / (c * c))
        Vs = PI_LO * a * a * (h - (z2 ** 3 - z1 ** 3) / (3 * c * c))
        if cfg[0] == 'wedge':
            n = cfg[1]; return s.term(Vs / n, wedge_dp2(n, R2) + h * h)
        k, r = cfg[1], F(cfg[2]); T = TRIG[k]
        rho2 = r * r * r2min
        if rho2 <= 0: return None
        Vc_lo = F(k, 2) * rho2 * T['s2_lo'] * h; Vc_hi = F(k, 2) * rho2 * T['s2_hi'] * h
        Vp = (Vs - Vc_hi) / k
        if Vp <= 0: return None
        t1 = s.term(Vc_lo, 4 * rho2 + h * h)
        # petal: (R - rho cos(pi/k))^2 + 4 R^2 sin^2(pi/k); R, rho irrational: bound R <= R_hi, rho cos >= lower
        R_hi = sqrt_hi(R2); rc_lo = sqrt_lo(rho2) * T['c_lo']
        t2 = s.term(Vp, (R_hi - rc_lo) ** 2 + 4 * R2 * T['s_hi'] ** 2 + h * h)
        if t1 is None or t2 is None: return None
        return min(t1, t2)


SC = 10 ** 30
def sqrt_lo(x): from math import isqrt; return F(isqrt(int(x * SC * SC)), SC)
def sqrt_hi(x): r = sqrt_lo(x); return r if r * r >= x else r + F(1, SC)


CFGS = [('wedge', n) for n in range(1, 13)] + [('core', k, '%.2f' % r) for k in range(3, 13) for r in np.arange(0.30, 1.001, 0.05)]


def fterm(Z, V, d2):
    lam = math.pi ** 2 / d2; Ci = np.minimum(12e6, 1e-11 * lam)
    return np.where(Ci > Z, V * (Ci - Z) ** 2 / np.maximum(Ci, 1e-300), -1.0)


def float_slab(a, c, Z, z1, z2, cfg):
    """vectorised float version (z1, z2 arrays, 0 <= z1 < z2): smallest cell term (slightly pessimised)."""
    h = z2 - z1; zmax2 = np.maximum(z1 * z1, z2 * z2); zmin2 = np.minimum(z1 * z1, z2 * z2)
    R2 = a * a * (1 - zmin2 / (c * c)); r2min = a * a * (1 - zmax2 / (c * c))
    Vs = math.pi * a * a * (h - (z2 ** 3 - z1 ** 3) / (3 * c * c))
    if cfg[0] == 'wedge':
        n = cfg[1]; dp2 = {1: 4, 2: 4, 3: 3, 4: 2, 5: 4 * 0.3455}.get(n, 1) * R2
        return fterm(Z, Vs / n, dp2 + h * h) * (1 - 1e-9)
    k, r = cfg[1], float(cfg[2]); rho2 = r * r * r2min
    Vc = k / 2 * rho2 * math.sin(2 * math.pi / k) * h; Vp = (Vs - Vc) / k
    t1 = fterm(Z, Vc, 4 * rho2 + h * h)
    t2 = fterm(Z, Vp, (np.sqrt(R2) - np.sqrt(np.maximum(rho2, 0)) * math.cos(math.pi / k)) ** 2 + 4 * R2 * math.sin(math.pi / k) ** 2 + h * h)
    return np.where((rho2 > 0) & (Vp > 0), np.minimum(t1, t2), -1.0) * (1 - 1e-9)


def search(a_nm, m, G=240, iters=26):
    """DP over the half body: grid z_j = c*j/G (j = 0..G). Slabs [z_i, z_j], i<j; the equator slab may be centred
    (symmetric [-z_j, z_j]).  Returns (B_float, partition) maximising the minimum cell term."""
    a = a_nm * 1e-9; c = m * a; Nz = float(nz_upper(F(m).limit_denominator(1000))); Z = 1.1 * (1 + Nz * 1.1) / (2 * 1.2566370e-6)
    zs = c * np.arange(G + 1) / G
    I, Jx = np.triu_indices(G + 1, 1)
    best = np.full(I.shape, -1.0); arg = np.zeros(I.shape, int)
    for q, cfg in enumerate(CFGS):
        v = float_slab(a, c, Z, zs[I], zs[Jx], cfg); bt = v > best; best[bt] = v[bt]; arg[bt] = q
    # centred slab [-z_j, z_j]
    cen = np.full(G + 1, -1.0); carg = np.zeros(G + 1, int)
    for q, cfg in enumerate(CFGS):
        v = float_slab(a, c, Z, -zs[1:], zs[1:], cfg); v = np.concatenate([[-1.0], v]); bt = v > cen; cen[bt] = v[bt]; carg[bt] = q
    W = np.full((G + 1, G + 1), -1.0); Wa = np.zeros((G + 1, G + 1), int); W[I, Jx] = best; Wa[I, Jx] = arg
    lo, hi = 0.0, float(max(best.max(), cen.max())); sol = None
    for _ in range(iters):
        B = (lo + hi) / 2
        # reach[j]: tip (z = c, index G) can be tiled down to z_j with all terms >= B
        reach = np.zeros(G + 1, bool); reach[G] = True; prev = np.full(G + 1, -1)
        for j in range(G, 0, -1):
            if not reach[j]: continue
            ok = (W[:j, j] >= B) & ~reach[:j]
            prev[:j][ok] = j; reach[:j] |= ok
        ok0 = reach[0]; okc = [j for j in range(1, G + 1) if reach[j] and cen[j] >= B]
        if ok0 or okc:
            lo = B
            # reconstruct: either ends at z_0 = 0 (two mirrored halves) or with a centred slab
            if okc:
                j = int(okc[0]); parts = [('c', j, CFGS[carg[j]])]
            else:
                j = 0; parts = []
            while j != G:
                k = int(prev[j]); parts.append(('s', int(j), k, CFGS[Wa[j, k]])); j = k
            sol = parts
        else:
            hi = B
    return lo, sol, G


def certify(a_nm, m, G, parts):
    """exact rational value of the partition (all cells, both halves)."""
    a = F(a_nm).limit_denominator(10 ** 6) * NM; mm = F(m).limit_denominator(1000); body = Body(a, mm); c = body.c
    terms = []; cells = 0; rows = []
    for p in parts:
        if p[0] == 'c':
            z = c * p[1] / G; t = body.slab(-z, z, p[2]); mult = 1
        else:
            z1, z2 = c * p[1] / G, c * p[2] / G; t = body.slab(z1, z2, p[3]); mult = 2
        if t is None: return None
        cfg = p[-1]; n = cfg[1] if cfg[0] == 'wedge' else 2 * cfg[1] if False else cfg[1] + 1
        cells += mult * (cfg[1] if cfg[0] == 'wedge' else cfg[1] + 1)
        terms.append(t); rows.append(dict(kind=p[0], idx=p[1:-1], cfg=list(cfg), term_eV=float(t / EV)))
    Bx = min(terms)
    return dict(a_nm=str(F(a_nm).limit_denominator(10 ** 6)), m=str(mm), G=G, cells=cells, B_exact_J=str(Bx), B_eV=float(Bx / EV),
                Nz_upper=float(body.Nz), Z=float(body.Z), slabs=rows)


BODIES = [(a, m) for a in [x / 4 for x in range(6, 121)] for m in [1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 10, 12]]

if __name__ == '__main__':
    if sys.argv[1] == 'shard':
        idx, K_ = int(sys.argv[2]), int(sys.argv[3]); out = []; t0 = time.time()
        G = int(os.environ.get('GRID', '240'))
        for q, (a, m) in enumerate(BODIES):
            if q % K_ != idx: continue
            Bf, parts, G_ = search(a, m, G)
            r = certify(a, m, G_, parts) if parts else None
            if r: r['B_float_eV'] = Bf / float(EV); out.append(r)
            print('a=%g nm m=%g: float %.6f eV, certified %s eV (%.0fs)' % (a, m, Bf / float(EV), ('%.6f' % r['B_eV']) if r else None, time.time() - t0), flush=True)
        os.makedirs(os.path.dirname(os.path.abspath(sys.argv[4])), exist_ok=True)
        json.dump(dict(shard=idx, results=out), open(sys.argv[4], 'w'), indent=1)
    elif sys.argv[1] == 'merge':
        import glob
        rs = [r for f in glob.glob(os.path.join(sys.argv[2], '**', 'p334s_*.json'), recursive=True) for r in json.load(open(f))['results']]
        rs.sort(key=lambda r: -F(r['B_exact_J']))
        for r in rs[:8]: print('a=%s nm m=%s: certified B >= %.6f eV (%d cells, Nz <= %.6f)' % (r['a_nm'], r['m'], r['B_eV'], r['cells'], r['Nz_upper']))
        same = [r for r in rs if F(r['a_nm']) == 5 and F(r['m']) == 5]
        if same: print('round-1 body (5, 5, 25) nm: certified B >= %.6f eV with %d cells (round 1: 0.399086 eV, 66 cells)' % (same[0]['B_eV'], same[0]['cells']))
        best = rs[0] if rs else None
        if best:
            # independent exact re-evaluation of the best partition
            parts = [(('c', s['idx'][0], tuple(s['cfg'])) if s['kind'] == 'c' else ('s', s['idx'][0], s['idx'][1], tuple(s['cfg']))) for s in best['slabs']]
            rr = certify(F(best['a_nm']), F(best['m']), best['G'], parts)
            assert rr['B_exact_J'] == best['B_exact_J']
            json.dump(best, open('best334.json', 'w'), indent=1)
            print('BEST: a = %s nm, m = %s, B_dense >= %.6f eV (round 1: %.6f eV) -> %s' % (best['a_nm'], best['m'], best['B_eV'], ROUND1,
                  'IMPROVED (certified, exact rational)' if best['B_eV'] > ROUND1 else 'not improved'))
        sys.exit(0 if best and best['B_eV'] > ROUND1 else 1)
