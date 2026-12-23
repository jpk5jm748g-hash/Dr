#!/usr/bin/env python3
"""179, stage 2 (one shard): rigorous comparison of the analytic pencil M(k) with the archived rational polygon P.

For every base segment j (k_j -> k_{j+1}, archived binary64 points) of this shard, and t_i = i/m (i = 0..m):
  * encloses M(k(t_i)) rigorously (outward-rounded interval arithmetic for c_r, l_r; a priori bounded dgemm sums;
    data budgets epsT/epsL of build179);
  * computes an upper bound d_i(n) of || M_n(k(t_i)) - P_n(t_i) ||  (max row sum of |Re|+|Im|), n = 2,4,6,8;
  * checks, in exact rational arithmetic, on every cell [t_i, t_{i+1}]:
        max(d_i, d_{i+1}) + (h_j/m)^2/8 * 3 sqrt(2n) Lam_n  <  tol_{j,n}
    (linear-interpolation remainder of the vector function M - P, P affine; ||M''||_2 <= 3 Lam_n by the PSD
    majorant lemma; row-sum norm <= sqrt(2n) * spectral norm), where tol_{j,n} is the exact minimum of the
    Rouche tolerances (1-e)(1-r)/||Y|| over the accepted subsegments of base segment j (tol179.py).
If every cell of every base segment passes (all shards), Theorem 179 applies: det M_n != 0 on the contour and
wind det M_n = wind det P_n = 2 for n = 2,4,6,8.
Usage: python3 -I cert179.py <a179 dir> build179.npz tol179.json <shard> <nshards> <m (power of 2)>
"""
import os, sys, json, time, math
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
import rig
t0 = time.time()
A179, BLD, TOL = sys.argv[1:4]; shard, nsh, m = map(int, sys.argv[4:7]); assert m & (m - 1) == 0
U = 2.0 ** -53
def gam(n): return n * U / (1 - n * U)
def up(x, n=64): return x * (1 + 3 * gam(n + 4)) + 1e-300
dn = lambda x: np.nextafter(x, -np.inf); upn = lambda x: np.nextafter(x, np.inf)
B = np.load(BLD); tol = json.load(open(TOL))
Tt, Lt = B['Tt'], B['Lt']; epsT, epsL = B['epsT'], B['epsL']; Lam = dict(zip((2, 4, 6, 8), B['Lam']))
u2, sg, kp, vo = B['u2'], B['sg'], B['kp'], B['vo']; pos = B['pos']; nS = len(u2)
z0 = np.where(~pos)[0]; assert len(z0) == 1 and u2[z0[0], 1] < 1e-60
rank = 8; pi_, pj_ = np.triu_indices(rank); R0 = 36
Tr, Ti, Lr, Li = Tt.real.copy(), Tt.imag.copy(), Lt.real.copy(), Lt.imag.copy()
T1 = up(np.abs(Tr) + np.abs(Ti), 2); L1 = up(np.abs(Lr) + np.abs(Li), 2)
samp = np.load(os.path.join(A179, 'contour_samples_r10.npz')); ks = samp['k']; nb = len(ks)
vz = np.load(os.path.join(A179, 'polygon_vertices_r10.npz')); PR, PI_ = vz['real'], vz['imag']; DEN = int(vz['denominator'])
assert DEN == 10 ** 12

# ---------------------------------------------------------------- interval helpers (lo, hi arrays)
def iadd(a, b): return dn(a[0] + b[0]), upn(a[1] + b[1])
def isub(a, b): return dn(a[0] - b[1]), upn(a[1] - b[0])
def imul(a, b):
    p = np.stack(np.broadcast_arrays(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])); return dn(p.min(0)), upn(p.max(0))
def isq(a):
    lo = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, np.minimum(a[0] * a[0], a[1] * a[1])); return dn(lo), upn(np.maximum(a[0] * a[0], a[1] * a[1]))
def idiv_pos(a, b):          # b > 0
    assert np.all(b[0] > 0)
    p = np.stack(np.broadcast_arrays(a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1])); return dn(p.min(0)), upn(p.max(0))
def pt(x): return (np.asarray(x, float), np.asarray(x, float))
def cadd(a, b): return (iadd(a[0], b[0]), iadd(a[1], b[1]))
def csub(a, b): return (isub(a[0], b[0]), isub(a[1], b[1]))
def cmul(a, b): return (isub(imul(a[0], b[0]), imul(a[1], b[1])), iadd(imul(a[0], b[1]), imul(a[1], b[0])))
def cdiv(a, b):
    d = iadd(isq(b[0]), isq(b[1])); n = cmul(a, (b[0], (-b[1][1], -b[1][0])))
    return (idiv_pos(n[0], d), idiv_pos(n[1], d))
def crmul(a, r): return (imul(a[0], r), imul(a[1], r))
def ball_of(lo, hi):        # exact ball containing the double interval [lo, hi]
    a, b = rig.from_float(lo), rig.from_float(hi); return ((a[0] + b[0]) // 2, (b[0] - a[0]) // 2 + 1)
PIlo, PIhi = rig.to_iv(rig.PI)
c8piR3 = (dn(8 * PIlo * R0 ** 3), upn(8 * PIhi * R0 ** 3))
SIG = (sg[:, 0], sg[:, 1]); KAP = (kp[:, 0], kp[:, 1]); U2 = (u2[:, 0], u2[:, 1]); VOL = (vo[:, 0], vo[:, 1])

def coeffs(k):
    """intervals of c_r(k), l_r(k) for all shells; k = ((rl,rh),(il,ih)) scalar complex interval."""
    kr, ki = k
    br, bi = ball_of(*kr), ball_of(*ki)
    s, c = rig.sincos(rig.mul_int(br, R0)); ea = rig.exp(rig.mul_int(neg := (-bi[0], bi[1]), R0))
    tv = lambda t: (np.array(t[0]), np.array(t[1]))
    E = (imul(tv(rig.to_iv(ea)), tv(rig.to_iv(c))), imul(tv(rig.to_iv(ea)), tv(rig.to_iv(s))))
    kk = ((np.array(kr[0]), np.array(kr[1])), (np.array(ki[0]), np.array(ki[1])))
    ik = ((-kk[1][1], -kk[1][0]), kk[0])
    k2 = cmul(kk, kk)
    inner = (isub(imul(ik[0], SIG), KAP), imul(ik[1], SIG))          # i k sigma_r - kappa_r
    h = cmul(E, inner); h = (iadd(h[0], pt(1.0)), h[1])
    num = cmul(k2, h)
    den = (isub(U2, k2[0]), (-k2[1][1] + 0 * U2[0], -k2[1][0] + 0 * U2[0]))
    c = cdiv(num, den); c = (iadd(c[0], pt(0.5)), c[1])
    # u = 0 shell: c = E (1 - i k R) - 1/2
    ikR = (imul(ik[0], pt(float(R0))), imul(ik[1], pt(float(R0))))
    c0 = cmul(E, (isub(pt(1.0), ikR[0]), (-ikR[1][1], -ikR[1][0]))); c0 = (isub(c0[0], pt(0.5)), c0[1])
    j0 = z0[0]
    for part in range(2):
        for e in range(2): c[part][e][j0] = c0[part][e]
    # l_r = -1/2 - beta vol_r,  beta = 6 E (i k R - 1) / (8 pi R^3)
    bet = cmul(E, (isub(ikR[0], pt(1.0)), ikR[1])); bet = (imul(bet[0], pt(6.0)), imul(bet[1], pt(6.0)))
    bet = (idiv_pos(bet[0], c8piR3), idiv_pos(bet[1], c8piR3))
    l = crmul(bet, VOL); l = ((dn(-0.5 - l[0][1]), upn(-0.5 - l[0][0])), (dn(-l[1][1]), upn(-l[1][0])))
    return c, l

def mid_rad(c):
    (rl, rh), (il, ih) = c
    mr = (rl + rh) / 2; mi = (il + ih) / 2
    rad = upn(np.maximum(rh - mr, mr - rl) + np.maximum(ih - mi, mi - il))   # >= modulus radius
    return mr, mi, rad

def enclose_M(klist):
    """returns Mmid (P,8,8) complex and Mrad (P,8,8) modulus radii, for a batch of k intervals."""
    P = len(klist)
    Cr = np.empty((P, nS)); Ci = np.empty((P, nS)); Cd = np.empty((P, nS))
    Gr = np.empty((P, nS)); Gi = np.empty((P, nS)); Gd = np.empty((P, nS))
    for p, k in enumerate(klist):
        c, l = coeffs(k); Cr[p], Ci[p], Cd[p] = mid_rad(c); Gr[p], Gi[p], Gd[p] = mid_rad(l)
    Sre = Cr @ Tr - Ci @ Ti + Gr @ Lr - Gi @ Li
    Sim = Cr @ Ti + Ci @ Tr + Gr @ Li + Gi @ Lr
    # lower triangle: T_r[j,i] = conj(T_r[i,j])
    Sre2 = Cr @ Tr + Ci @ Ti + Gr @ Lr + Gi @ Li
    Sim2 = Ci @ Tr - Cr @ Ti + Gi @ Lr - Gr @ Li
    C1 = np.abs(Cr) + np.abs(Ci); G1 = np.abs(Gr) + np.abs(Gi)
    rnd = gam(nS + 8) * up(C1 @ T1 + G1 @ L1, nS)
    ivr = up(Cd @ T1 + Gd @ L1, nS)
    cmax = up(np.max(C1 + Cd, axis=1), 2); gmax = up(np.max(G1 + Gd, axis=1), 2)
    dat = up(cmax[:, None] * epsT[None, :] + gmax[:, None] * epsL[None, :], 2)
    radS = up(rnd + ivr + dat, 4)
    Mm = np.zeros((P, rank, rank), complex); Mr = np.zeros((P, rank, rank))
    S = Sre + 1j * Sim; S2 = Sre2 + 1j * Sim2
    for q, (i, j) in enumerate(zip(pi_, pj_)):
        Mm[:, i, j] = -3 * S[:, q]; Mr[:, i, j] = radS[:, q]
        if i != j: Mm[:, j, i] = -3 * S2[:, q]; Mr[:, j, i] = radS[:, q]
    Mm[:, range(rank), range(rank)] += 2.5
    Mr = up(3 * Mr + 4 * U * np.abs(Mm), 4)
    return Mm, Mr

def k_at(j, i):
    """interval enclosure of k_j + (i/m)(k_{j+1} - k_j) (real and imaginary parts)."""
    a, b = ks[j], ks[(j + 1) % nb]; t = Fr(i, m)
    out = []
    for x0, x1 in ((a.real, b.real), (a.imag, b.imag)):
        v = Fr(x0) + t * (Fr(x1) - Fr(x0)); f = float(v)
        out.append((dn(f), upn(f)))
    return tuple(out)

def defect_norms(j, i, Mm, Mr):
    Pn = ((m - i) * PR[j].astype(np.int64) + i * PR[(j + 1) % nb]) / (m * DEN) + 1j * (((m - i) * PI_[j].astype(np.int64) + i * PI_[(j + 1) % nb]) / (m * DEN))
    D = Mm - Pn
    rad = up(1.415 * Mr + 2 * U * (np.abs(Pn.real) + np.abs(Pn.imag)) + 2 * U * (np.abs(D.real) + np.abs(D.imag)), 4)
    E = np.abs(D.real) + np.abs(D.imag) + rad
    return {n: float(up(np.max(E[:n, :n].sum(axis=1)), 2 * n)) for n in (2, 4, 6, 8)}

js = [j for j in range(nb) if j * nsh // nb == shard]
tolx = {n: [Fr(s) for s in tol[str(n)]['per_base_segment_min_tol_exact']] for n in (2, 4, 6, 8)}
s2n = {}
for n in (2, 4, 6, 8):
    s = Fr(upn(math.sqrt(2 * n))); assert s * s >= 2 * n; s2n[n] = s
res = dict(shard=shard, nshards=nsh, m=m, segments=js, cells=0, failed=[], worst_ratio={str(n): 0.0 for n in (2, 4, 6, 8)},
           worst_defect={str(n): 0.0 for n in (2, 4, 6, 8)})
deadline = float(os.environ.get('DEADLINE_S', '1e9'))
for j in js:
    if time.time() - t0 > deadline: res['timeout'] = True; break
    kl = [k_at(j, i) for i in range(m + 1)]
    Mm, Mr = enclose_M(kl)
    d = [defect_norms(j, i, Mm[i], Mr[i]) for i in range(m + 1)]
    a, b = ks[j], ks[(j + 1) % nb]
    h2 = (Fr(b.real) - Fr(a.real)) ** 2 + (Fr(b.imag) - Fr(a.imag)) ** 2
    for i in range(m):
        res['cells'] += 1
        for n in (2, 4, 6, 8):
            rem = h2 / (m * m) / 8 * 3 * s2n[n] * Fr(float(Lam[n]))
            lhs = max(Fr(d[i][n]), Fr(d[i + 1][n])) + rem
            ratio = float(lhs / tolx[n][j])
            res['worst_ratio'][str(n)] = max(res['worst_ratio'][str(n)], ratio)
            res['worst_defect'][str(n)] = max(res['worst_defect'][str(n)], d[i][n], d[i + 1][n])
            if not lhs < tolx[n][j]: res['failed'].append([j, i, n, ratio])
    print('segment', j, 'done', round(time.time() - t0), 's', {n: round(res['worst_ratio'][str(n)], 4) for n in (2, 4, 6, 8)}, flush=True)
res['seconds'] = round(time.time() - t0)
res['certified'] = (not res['failed']) and not res.get('timeout', False) and len(js) > 0
json.dump(res, open(f'result_{shard}.json', 'w'), indent=1)
print('CERTIFIED' if res['certified'] else 'NOT CERTIFIED', json.dumps({k: res[k] for k in ('cells', 'worst_ratio', 'seconds')}))
