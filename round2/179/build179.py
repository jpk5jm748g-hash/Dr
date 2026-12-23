#!/usr/bin/env python3
"""179, stage 1: rigorous data for the analytic projected pencil
      M(k) = 2.5 I - 3 sum_r [ c_r(k) T_r + l_r(k) L_r ]        (8x8; ranks n = 2,4,6,8 are leading blocks)
built from the archived R10 basis V (contour_samples_r10.npz['basis'], taken as exact data).

Output (build179.npz):
  Tt, Lt      : floating Gram data per spectral shell r (36 upper-triangle entries), computed here;
  epsT, epsL  : rigorous bounds  sum_r |T_r,ij(exact) - Tt_r,ij| <= epsT_ij  (same for L);
  shell data  : u_r^2, sigma_r = sin(u_r R)/u_r, kappa_r = cos(u_r R), vol_r as outward binary64 intervals;
  Lam[n]      : rigorous upper bound of lambda_max( sum_r A_r T_r + B_r L_r ) (leading n x n block), where
                A_r >= sup_contour |c_r''|, B_r >= sup_contour |l_r''|  (closed-form majorants, README).
Rigour: exact integer ball arithmetic for every transcendental constant (rig.py, stdlib only), binary64 with a
priori error bounds for every floating sum/product (gamma_n = n u/(1-n u), valid for any summation order, with
or without FMA), exact rational LDL^T for the eigenvalue bound.
Usage: python3 -I build179.py <dir with contour_samples_r10.npz>
"""
import os, sys, json, time, math
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
import rig
t0 = time.time()
U = 2.0 ** -53
def gam(n): return n * U / (1 - n * U)
def up(x, n=64):            # upward inflation of a computed nonnegative sum/product of length <= n
    return x * (1 + 3 * gam(n + 4)) + 1e-300
dn = lambda x: np.nextafter(x, -np.inf); upn = lambda x: np.nextafter(x, np.inf)

D = np.load(os.path.join(sys.argv[1], 'contour_samples_r10.npz'))
V = D['basis']; rank = V.shape[1]
half = (24, 24, 2); pad = (120, 120, 80)
parity = np.array([[1, -1, 1], [-1, 1, 1], [-1, -1, -1]])
def expand(v):            # exact (flips and sign changes), identical to Model.expand of the archive
    x = v.reshape((3, *half))
    for i in range(3): x = np.concatenate([np.flip(x, axis=i + 1) * parity[:, i].reshape(3, 1, 1, 1), x], axis=i + 1)
    return x
aliases = [(0, 0, 0)] + [tuple(a if j == i else 0 for j in range(3)) for i in range(3) for a in (-1, 1)]
R0 = 36

# ---------------------------------------------------------------- twiddles e^{-2 pi i j/n}, rigorous balls
def twiddle(n):
    re = np.empty(n); im = np.empty(n); rad = 0.0
    for j in range(n):
        s, c = rig.sincos(rig.div_int(rig.mul_int(rig.PI, 2 * j), n))
        cl, ch = rig.to_iv(c); sl, sh = rig.to_iv(s)
        re[j] = (cl + ch) / 2; im[j] = -(sl + sh) / 2
        rad = max(rad, max(ch - re[j], re[j] - cl) + max(sh + im[j], -im[j] - sl))
    return re, im, rad * 1.001 + 1e-300

def dft_axis(Yr, Yi, e_in, n, axis):
    """unnormalised DFT along `axis` (input supported on the first K indices); uniform modulus error bounds."""
    K = Yr.shape[axis]
    wr, wi, rho = twiddle(n)
    idx = (np.arange(n)[:, None] * np.arange(K)[None, :]) % n
    Wr = wr[idx]; Wi = wi[idx]
    Yr = np.moveaxis(Yr, axis, 0); Yi = np.moveaxis(Yi, axis, 0); sh = Yr.shape
    Yr2 = Yr.reshape(K, -1); Yi2 = Yi.reshape(K, -1)
    Zr = Wr @ Yr2 - Wi @ Yi2; Zi = Wr @ Yi2 + Wi @ Yr2
    A1 = np.abs(Yr2) + np.abs(Yi2)
    rnd = gam(K + 2) * up(np.max((np.abs(Wr) + np.abs(Wi)) @ A1), K)
    e_out = up(rnd + rho * up(np.max(A1.sum(axis=0)), K) + K * e_in, 8)
    Zr = np.moveaxis(Zr.reshape((n,) + sh[1:]), 0, axis); Zi = np.moveaxis(Zi.reshape((n,) + sh[1:]), 0, axis)
    return Zr, Zi, e_out

F = np.empty((rank, 3, int(np.prod(pad))), complex); rho = np.zeros(rank)
for j in range(rank):
    f = expand(V[:, j]); e_vec = 0.0
    for a in range(3):
        Yr, Yi, e = f[a].real.copy(), f[a].imag.copy(), 0.0
        for ax, n in ((2, pad[2]), (1, pad[1]), (0, pad[0])):
            Yr, Yi, e = dft_axis(Yr, Yi, e, n, ax)
        F[j, a] = (Yr + 1j * Yi).ravel(); e_vec = max(e_vec, e)
    rho[j] = e_vec
print('DFT done', round(time.time() - t0), 's; uniform |F error| per vector', rho.max(), flush=True)
Amod = np.zeros((rank, F.shape[2]))
for a in range(3): Amod += np.abs(F[:, a, :])
Amod = up(Amod, 4); Nxi = F.shape[2]
S1 = up(Amod.sum(axis=1), Nxi); S2 = up((Amod * Amod).sum(axis=1), Nxi); del Amod

# ---------------------------------------------------------------- sinc^2 weights and unit wave vectors (intervals)
PIlo, PIhi = rig.to_iv(rig.PI)
sinc_cache = {}
def sinc_iv(ii, n):         # sin(pi ii/n)/(pi ii/n), rigorous
    if ii == 0: return 1.0, 1.0
    if (ii, n) not in sinc_cache:
        x = rig.div_int(rig.mul_int(rig.PI, ii), n); s, _ = rig.sincos(x)
        sinc_cache[(ii, n)] = rig.to_iv(rig.div(s, x))
    return sinc_cache[(ii, n)]
def imul(al, ah, bl, bh):
    p = np.stack(np.broadcast_arrays(al * bl, al * bh, ah * bl, ah * bh)); return dn(p.min(0)), upn(p.max(0))
inds = [np.rint(np.fft.fftfreq(n) * n).astype(np.int64) for n in pad]
base = np.meshgrid(*inds, indexing='ij', sparse=True)
zkeymax = (pad[2] + pad[2] // 2) ** 2 + 1
pi_, pj_ = np.triu_indices(rank)
allkey = []; allT = []; allL = []; rho_w = 0.0; rho_q = 0.0; maxcnt = 0
for alias in aliases:
    ix, iy, iz = [a + b * p for a, b, p in zip(base, alias, pad)]
    key = ((ix * ix + iy * iy) * zkeymax + iz * iz).ravel(); keys, inv = np.unique(key, return_inverse=True); maxcnt = max(maxcnt, int(np.bincount(inv).max()))
    wl = np.ones((1, 1, 1)); wh = np.ones((1, 1, 1))
    for ii, n, ax in zip((ix, iy, iz), pad, range(3)):
        vals = [sinc_iv(int(t), n) for t in ii.ravel()]
        lo = np.array([v[0] for v in vals]); hi = np.array([v[1] for v in vals])
        lo2, hi2 = imul(lo, hi, lo, hi); lo2 = np.maximum(lo2, 0)
        shp = [1, 1, 1]; shp[ax] = -1
        wl, wh = imul(wl, wh, lo2.reshape(shp), hi2.reshape(shp))
    wl = np.broadcast_to(wl, pad).ravel(); wh = np.broadcast_to(wh, pad).ravel()
    w = (wl + wh) / 2; rho_w = max(rho_w, float(np.max(wh - wl)) * 1.001)   # absolute: |w - w~| <= rho_w
    assert np.all(wh <= 1 + 1e-12)
    ql = []; qh = []
    for ii, ax in zip((ix, iy, iz), range(3)):
        t = np.broadcast_to(ii, pad).astype(float).ravel()
        if ax < 2: l, h = dn(t / 10), upn(t / 10)
        else:
            l, h = imul(t, t, PIlo, PIhi); l, h = dn(l / 20), upn(h / 20)
        ql.append(l); qh.append(h)
    q2l = 0; q2h = 0
    for l, h in zip(ql, qh):
        sl = np.where((l <= 0) & (h >= 0), 0, np.minimum(l * l, h * h)); sh_ = np.maximum(l * l, h * h)
        q2l = dn(q2l + dn(sl)); q2h = upn(q2h + upn(sh_))
    zero = ((np.broadcast_to(ix, pad) == 0) & (np.broadcast_to(iy, pad) == 0) & (np.broadcast_to(iz, pad) == 0)).ravel()
    nl = np.where(zero, 1, dn(np.sqrt(np.maximum(q2l, 0)))); nh = np.where(zero, 1, upn(np.sqrt(q2h)))
    assert np.all(nl[~zero] > 0)
    Z = np.zeros((rank, Nxi), complex)
    for a in range(3):
        l, h = ql[a], qh[a]
        c = [l / nl, l / nh, h / nl, h / nh]
        hl = np.where(zero, 0, dn(np.min(c, axis=0))); hh = np.where(zero, 0, upn(np.max(c, axis=0)))
        hm = (hl + hh) / 2; rho_q = max(rho_q, float(np.max(hh - hl)) * 1.001)
        Z += F[:, a, :] * hm[None, :]
    del ql, qh, q2l, q2h, nl, nh
    TT = np.empty((len(keys), len(pi_)), complex); LL = np.empty_like(TT)
    def bc(x): return np.bincount(inv, weights=x.real, minlength=len(keys)) + 1j * np.bincount(inv, weights=x.imag, minlength=len(keys))
    for p, (i, j) in enumerate(zip(pi_, pj_)):
        tot = np.sum(F[i].conj() * F[j], axis=0) * w; lon = Z[i].conj() * Z[j] * w
        TT[:, p] = bc(tot - lon); LL[:, p] = bc(lon)
    allkey.append(keys); allT.append(TT); allL.append(LL); del Z
    print('alias', alias, len(keys), round(time.time() - t0), 's', flush=True)
keys, inv = np.unique(np.concatenate(allkey), return_inverse=True)
T = np.zeros((len(keys), len(pi_)), complex); L = np.zeros_like(T); off = 0
for a, b in zip(allT, allL):
    ix = inv[off:off + len(a)]; np.add.at(T, ix, a); np.add.at(L, ix, b); off += len(a)
del allT, allL, F
SC = 8 * int(np.prod(pad))       # exact normalisation: ortho DFT (1/prod(pad)) times the 1/sqrt(8)^2 of the basis
T /= SC; L /= SC
# ---------------------------------------------------------------- data error budget (README, "Gram data")
eta1 = 1.0001 * rho_q + 2.01 * gam(8)
alpha = 1.0001 + 1.0003 * 3.0001 + 1.0001 * 3.0001 * eta1 + 0.01
beta = 3 * 1.0001 + 1.0001 * 3.0001 ** 2 + 0.01
delta = 3 * (rho_w + rho_q) + 10 * gam(12) + 2.1 * gam(7 * maxcnt + 16) + 4.1 * eta1
eps = np.zeros(len(pi_))
for p, (i, j) in enumerate(zip(pi_, pj_)):
    e = 7 * 1.0001 * (alpha * (rho[i] * S1[j] + rho[j] * S1[i]) + beta * rho[i] * rho[j] * Nxi + delta * math.sqrt(S2[i] * S2[j]))
    eps[p] = up(e / SC * (1 + 4 * U), 8)
    if p == 0: print('budget terms', alpha * (rho[i] * S1[j] + rho[j] * S1[i]), beta * rho[i] * rho[j] * Nxi, delta * math.sqrt(S2[i] * S2[j]), 'maxcnt', maxcnt, flush=True)
epsT = up(eps + 2 * U * np.abs(T).sum(axis=0), len(keys)); epsL = up(eps + 2 * U * np.abs(L).sum(axis=0), len(keys))
print('data budgets: max epsT', epsT.max(), 'max epsL', epsL.max(), 'rho_w', rho_w, 'rho_q', rho_q, flush=True)

# ---------------------------------------------------------------- shell scalars, exact integer balls
A2 = keys // zkeymax; B2 = keys % zkeymax          # u^2 = A2/100 + B2 pi^2/400
pi2_400 = rig.div_int(rig.mul(rig.PI, rig.PI), 400)
nS = len(keys)
u2 = np.empty((nS, 2)); sg = np.empty((nS, 2)); kp = np.empty((nS, 2)); vo = np.empty((nS, 2)); uu = np.empty((nS, 2))
for r in range(nS):
    a, b = int(A2[r]), int(B2[r])
    x2 = rig.add(rig.ball_frac(a, 100), rig.mul_int(pi2_400, b))
    u2[r] = rig.to_iv(x2)
    if a == 0 and b == 0:
        sg[r] = (R0, R0); kp[r] = (1, 1); vo[r] = rig.to_iv(rig.div_int(rig.mul_int(rig.PI, 4 * R0 ** 3), 3)); uu[r] = (0, 0); continue
    u = rig.sqrt(x2); uR = rig.mul_int(u, R0); s, c = rig.sincos(uR)
    uu[r] = rig.to_iv(u); sg[r] = rig.to_iv(rig.div(s, u)); kp[r] = rig.to_iv(c)
    vo[r] = rig.to_iv(rig.div(rig.mul_int(rig.mul(rig.PI, rig.sub(s, rig.mul(uR, c))), 4), rig.mul(rig.mul(u, u), u)))
print('shell scalars', nS, round(time.time() - t0), 's', flush=True)

# ---------------------------------------------------------------- second-derivative majorants A_r, B_r
# c_r = 1/2 + k^2 G(k), G(k) = int_0^R e^{ikr} sin(u r)/u dr  =>  c'' = 2G + 4kG' + k^2 G'',
# |G^{(m)}| <= int_0^R r^m e^{a r} min(r, 1/u) dr <= e^{aR} [ r0^{m+2}/(m+2) + R^{m+1}/((m+1) u) ]  (any r0 in [0,R]),
# with a = max(-Im k) = 0.03 on the contour and |k| <= kmax.  l'' = 6 vol R^2 e^{ikR}(1+ikR)/(8 pi R^3).
ks = D['k']; assert ks.imag.min() >= -0.03 and ks.imag.max() <= 0 and ks.real.min() >= 0
eaR = upn(rig.to_iv(rig.exp(rig.ball_frac(108, 100)))[1] * (1 + 1e-13))
kmax = upn(math.sqrt(max(abs(complex(z)) ** 2 for z in ks) * (1 + 1e-13)) * (1 + 1e-13))
ul = uu[:, 0]; pos = ul > 0
inv_u = np.where(pos, upn(1 / np.where(pos, ul, 1)), np.inf)          # >= 1/u
def Ibound(m):
    r0 = np.minimum(float(R0), inv_u)
    t1 = upn(upn(r0 ** (m + 2)) * (1 + 1e-13) / (m + 2))
    t2 = np.where(pos, upn((R0 ** (m + 1)) / (m + 1) * inv_u * (1 + 1e-13)), 0)
    v = upn(eaR * upn(t1 + t2) * (1 + 1e-13))
    return np.where(pos, v, upn(eaR * R0 ** (m + 2) / (m + 2) * (1 + 1e-13)))
Acpp = upn((2 * Ibound(0) + 4 * kmax * Ibound(1) + kmax * kmax * Ibound(2)) * (1 + 1e-13))
volabs = np.maximum(np.abs(vo[:, 0]), np.abs(vo[:, 1]))
Bcpp = upn(6 / (8 * PIlo * R0 ** 3) * volabs * R0 * R0 * eaR * (kmax * R0 + 1) * (1 + 1e-12))

def herm(x):
    W = np.zeros((rank, rank), x.dtype); W[pi_, pj_] = x; W[pj_, pi_] = x.conj(); return W
def lam_upper(Hm, Herr_F):
    """rigorous upper bound of lambda_max(H) for Hermitian H with ||H - Hm||_F <= Herr_F (Hm floating, exact data)."""
    n = Hm.shape[0]; lam = float(np.linalg.eigvalsh(Hm).max()); mu = lam + 1e-9 * abs(lam) + 1e-12
    Rm = np.block([[Hm.real, -Hm.imag], [Hm.imag, Hm.real]])
    Mx = [[(Fr(mu) if i == j else 0) - Fr(float(Rm[i, j])) for j in range(2 * n)] for i in range(2 * n)]
    for k in range(2 * n):                   # exact LDL^T: all pivots > 0  <=>  mu I - Hm positive definite
        assert Mx[k][k] > 0, 'LDL pivot not positive'
        for i in range(k + 1, 2 * n):
            f = Mx[i][k] / Mx[k][k]
            for j in range(k + 1, 2 * n): Mx[i][j] -= f * Mx[k][j]
    return upn((mu + Herr_F) * (1 + 1e-15))
W = Acpp @ T + Bcpp @ L
Werr = up(gam(nS + 2) * (Acpp @ (np.abs(T.real) + np.abs(T.imag)) + Bcpp @ (np.abs(L.real) + np.abs(L.imag))), nS) \
    + up(Acpp.max() * epsT + Bcpp.max() * epsL, 4)
Wm = herm(W); We = herm(Werr.astype(complex)).real
Lam = {}
for n in (2, 4, 6, 8):
    eF = upn(math.sqrt(float(np.sum(We[:n, :n] ** 2)) * (1 + 1e-13)) * (1 + 1e-13))
    Lam[n] = lam_upper(Wm[:n, :n], eF)
print('Lambda_n upper bounds', Lam, round(time.time() - t0), 's', flush=True)
np.savez(os.environ.get('B179_OUT', 'build179.npz'), Tt=T, Lt=L, epsT=epsT, epsL=epsL, u2=u2, sg=sg, kp=kp, vo=vo,
         pos=pos, Lam=np.array([Lam[n] for n in (2, 4, 6, 8)]), kmax=kmax)
json.dump(dict(shells=int(nS), rho_F=rho.tolist(), rho_w=rho_w, rho_q=rho_q, epsT_max=float(epsT.max()),
               epsL_max=float(epsL.max()), Lambda={str(n): Lam[n] for n in Lam}, seconds=round(time.time() - t0)),
          open('build179.json', 'w'), indent=1)
print('BUILD OK', round(time.time() - t0), 's')
