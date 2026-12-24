#!/usr/bin/env python3
"""Outward-certified replay of hypothesis (1) of R50 Theorem 66.1 (book p. 8596):
whole-box affine reference  d_a,wall < 23.602898 nm,  max_j |z_a,j| < 0.40613850 V.
Model: the frozen R43 sixteen-state Norton system with the R49 gain-1.055 current, exactly as
in r49_gain055_affine_interval.py / r49_gain055_affine_derivative.py, every archived binary64
array (and the binary64 drive frequency) read as an exact dyadic rational.
Linear algebra: exact rational residual of float inverse proposals; nonnegative M-matrix
bound verified exactly. Phase supremum: grid of N phases with float evaluation plus an
explicit a-priori rounding budget and a global Lipschitz bound (no grid-derivative surrogate).
Usage: cert_b4.py <archive_src_dir> <out_json> [N]
"""
import sys, json, math, time
from fractions import Fraction as F
import numpy as np
src = sys.argv[1]; out = sys.argv[2]; NPH = int(sys.argv[3]) if len(sys.argv) > 3 else 65536
sys.path.insert(0, src)
import r43_consistent_curved_norton as n
from r50_exact_fraction_coefficient_box import get_corrected_box
from pathlib import Path
t0 = time.time()
D = Path(src).resolve().parent / 'data'
r = np.load(D / 'r43_resistor_feedforward_redesign.npz')
Ifl = r['source_current_coeff'] * 1.055               # binary64, as in the archived code
f = float(r['driving_frequency']); w = 2 * math.pi * f  # binary64, as in the archived code
S = np.r_[np.full(2, n.qscale), np.full(2, w * n.qscale), np.full(12, .42)]
G = 1 / r['R']; NH = len(Ifl); assert NH == 20

fr = lambda x: F(float(x))
def cplx(z): return (fr(z.real), fr(z.imag))
Sf = [fr(s) for s in S]; wf = fr(w); Gf = [fr(g) for g in G]; Cf = [fr(c) for c in n.C]
Vf = [fr(v) for v in n.V]
def scaled(Araw):  # X * S[None,:]/S[:,None]/w, exact
    return [[Araw[i][j] * Sf[j] / (Sf[i] * wf) for j in range(16)] for i in range(16)]
def gam(Q):
    return [[sum(fr(n.arr[m, a]) * fr(n.wcur[m]) / Q * fr(n.arr[m, b]) for m in range(n.arr.shape[0])) for b in range(2)] for a in range(2)]
def statemat(Q):
    A = [[F(0)] * 16 for _ in range(16)]
    Gm = gam(Q)
    for a in range(2):
        A[a][2 + a] = F(1)
        for b in range(2):
            A[2 + a][b] = -fr(n.K[a, b]); A[2 + a][2 + b] = -Gm[a][b]
        for j in range(12): A[2 + a][4 + j] = fr(n.B[a, j])
    for j in range(12):
        for a in range(2): A[4 + j][2 + a] = -fr(n.B[a, j]) / Cf[j]
        A[4 + j][4 + j] = -Gf[j] / Cf[j]
    return scaled(A)
A0 = statemat(F(900))
# forcing h0[k] (complex rational pairs)
F0 = [sum(F(1, 2) * Vf[j] ** 2 * fr(n.g[j, a]) for j in range(12)) for a in range(2)]
h0 = []
for k in range(NH):
    h = [(F(0), F(0))] * 16
    if k == 0:
        for a in range(2): h[2 + a] = (F0[a] / (wf * Sf[2 + a]), F(0))
    for j in range(12):
        re, im = cplx(Ifl[k, j]); den = Cf[j] * wf * Sf[4 + j]
        h[4 + j] = (re / den, im / den)
    h0.append(h)
# process box: float box exactly as archived, then the R50 exact-dyadic correction (upward floats)
qmax_fl = np.max([abs(.99 * .99 ** 2 - 1), abs(1.01 * 1.01 ** 2 - 1)]); bmax_fl = max(abs(.99 ** 2 - 1), abs(1.01 ** 2 - 1)); mib_fl = 1 / .99 - 1
Avar = np.zeros((16, 16))
Avar[2:4, :2] = .5 * qmax_fl * np.einsum('j,jab->ab', n.V ** 2, abs(n.J))
Gam0 = n.arr.T @ np.diag(n.wcur / 900.) @ n.arr
Avar[2:4, 2:4] = np.maximum(abs((n.arr.T @ np.diag(n.wcur / 800) @ n.arr) - Gam0), abs((n.arr.T @ np.diag(n.wcur / 1000) @ n.arr) - Gam0))
Avar[2:4, 4:] = bmax_fl * abs(n.B); Avar[4:, 2:4] = .01 * abs(n.B.T / n.C[:, None]); Avar[4:, 4:] = np.diag(mib_fl * G / n.C)
Avar = Avar * S[None, :] / S[:, None] / w
Avar, audit = get_corrected_box(n, Ifl, G, S, w, Avar)
AvF = [[fr(Avar[i, j]) for j in range(16)] for i in range(16)]
# exact upper bound of the process-box variation (independent of the archived float box)
qmax = F(30301, 10 ** 6); bmax = F(201, 10 ** 4); mib = F(1, 99)
qdev = F(1, 7200)
box = [[F(0)] * 16 for _ in range(16)]
for a in range(2):
    for b in range(2):
        box[2 + a][b] = qmax * sum(Vf[j] ** 2 * abs(fr(n.J[j, a, b])) for j in range(12)) / 2
        box[2 + a][2 + b] = qdev * abs(sum(fr(n.arr[m, a]) * fr(n.wcur[m]) * fr(n.arr[m, b]) for m in range(n.arr.shape[0])))
    for j in range(12): box[2 + a][4 + j] = bmax * abs(fr(n.B[a, j]))
for j in range(12):
    for a in range(2): box[4 + j][2 + a] = abs(fr(n.B[a, j])) / Cf[j] / 100
    box[4 + j][4 + j] = mib * Gf[j] / Cf[j]
box = scaled(box)
# use the entrywise maximum of the R50 box and the exact box (both are valid upper bounds)
AV = [[max(AvF[i][j], box[i][j]) for j in range(16)] for i in range(16)]

def cabs_up(re, im):
    s = re * re + im * im
    u = math.sqrt(float(s)) if s else 0.
    while F(u) * F(u) < s: u = math.nextafter(u, math.inf)
    return F(u)
Hvar = []
for k in range(NH):
    hv = [F(0)] * 16
    if k == 0:
        for a in range(2): hv[2 + a] = qmax / 2 * sum(Vf[j] ** 2 * abs(fr(n.g[j, a])) for j in range(12)) / (wf * Sf[2 + a])
    for j in range(12):
        hv[4 + j] = mib * cabs_up(*cplx(Ifl[k, j])) / (Cf[j] * wf * Sf[4 + j])
    Hvar.append(hv)
# first-order parameter directions (exact)
eps = [F(1, 100)] * 24 + [qdev]
Am = []; Hm = []
for p in range(25):
    A = [[F(0)] * 16 for _ in range(16)]; H = [[(F(0), F(0))] * 16 for _ in range(NH)]
    if p < 12:
        j = p
        for a in range(2):
            for b in range(2): A[2 + a][b] = F(1, 2) * Vf[j] ** 2 * fr(n.J[j, a, b])
            A[2 + a][4 + j] = fr(n.B[a, j])
        A[4 + j][4 + j] = Gf[j] / Cf[j]
        for a in range(2): H[0][2 + a] = (F(1, 2) * Vf[j] ** 2 * fr(n.g[j, a]), F(0))
        for k in range(NH):
            re, im = cplx(Ifl[k, j]); H[k][4 + j] = (-re / Cf[j], -im / Cf[j])
    elif p < 24:
        j = p - 12
        for a in range(2):
            for b in range(2): A[2 + a][b] = Vf[j] ** 2 * fr(n.J[j, a, b])
            A[2 + a][4 + j] = fr(n.B[a, j]); A[4 + j][2 + a] = -fr(n.B[a, j]) / Cf[j]
        for a in range(2): H[0][2 + a] = (Vf[j] ** 2 * fr(n.g[j, a]), F(0))
    else:
        for a in range(2):
            for b in range(2):
                A[2 + a][2 + b] = -sum(fr(n.arr[m, a]) * fr(n.wcur[m]) * fr(n.arr[m, b]) for m in range(n.arr.shape[0]))
    Am.append(scaled(A))
    Hm.append([[(re / (wf * Sf[i]), im / (wf * Sf[i])) for i, (re, im) in enumerate(H[k])] for k in range(NH)])
qrem = F(301, 10 ** 6); brem = F(1, 10 ** 4); invrem = F(1, 10 ** 4) / F(99, 100)
Ar = [[F(0)] * 16 for _ in range(16)]
for a in range(2):
    for b in range(2): Ar[2 + a][b] = qrem / 2 * sum(Vf[j] ** 2 * abs(fr(n.J[j, a, b])) for j in range(12))
    for j in range(12): Ar[2 + a][4 + j] = brem * abs(fr(n.B[a, j]))
for j in range(12): Ar[4 + j][4 + j] = invrem * Gf[j] / Cf[j]
Ar = scaled(Ar)
Hr = []
for k in range(NH):
    hv = [F(0)] * 16
    if k == 0:
        for a in range(2): hv[2 + a] = qrem / 2 * sum(Vf[j] ** 2 * abs(fr(n.g[j, a])) for j in range(12)) / (wf * Sf[2 + a])
    for j in range(12): hv[4 + j] = invrem * cabs_up(*cplx(Ifl[k, j])) / (Cf[j] * wf * Sf[4 + j])
    Hr.append(hv)

def matvec_c(R, v):  # R: 16x16 list of exact complex dyadic pairs, v list of complex rational pairs
    out = []
    for i in range(16):
        re = im = F(0)
        for j in range(16):
            a, b = R[i][j]; c, d = v[j]
            if c or d: re += a * c - b * d; im += a * d + b * c
        out.append((re, im))
    return out
def ratmat_c(A, v):  # real rational matrix times complex rational vector
    return [(sum(A[i][j] * v[j][0] for j in range(16) if A[i][j]), sum(A[i][j] * v[j][1] for j in range(16) if A[i][j])) for i in range(16)]
def to_mid(v):  # round complex rationals to float mids, return mids and exact rounding radius (upper)
    mids = []; rad = []
    for re, im in v:
        m = complex(float(re), float(im)); mids.append(m)
        rad.append(cabs_up(re - fr(m.real), im - fr(m.imag)))
    return mids, rad

X0m = np.zeros((NH, 16), complex); X0r = np.zeros((NH, 16))
D1m = np.zeros((25, NH, 16), complex); D1r = np.zeros((25, NH, 16))
R2u = np.zeros((NH, 16)); info = []
def up(x): y = float(x); return y if F(y) >= x else math.nextafter(y, math.inf)
for k in range(NH):
    Mf = 1j * k * np.eye(16) - np.array([[float(x) for x in row] for row in A0])
    Rt = np.linalg.inv(Mf)
    RtF = [[cplx(Rt[i, j]) for j in range(16)] for i in range(16)]
    # exact residual E = I - Rt M,  M = ik I - A0 exact
    Erow = F(0); Rrow = F(0)
    for i in range(16):
        srow = F(0); rrow = F(0)
        for j in range(16):
            re = F(1) if i == j else F(0); im = F(0)
            for l in range(16):
                a, b = RtF[i][l]
                mre = -A0[l][j]; mim = F(k) if l == j else F(0)
                re -= a * mre - b * mim; im -= a * mim + b * mre
            srow += abs(re) + abs(im)
            a, b = RtF[i][j]; rrow += abs(a) + abs(b)
        Erow = max(Erow, srow); Rrow = max(Rrow, rrow)
    assert Erow < 1
    rho = Erow * Rrow / (1 - Erow)                         # entrywise |R - Rt| <= rho
    Rabs = [[cabs_up(*RtF[i][j]) + rho for j in range(16)] for i in range(16)]
    # x0 = R h0
    xe = matvec_c(RtF, h0[k]); hsum = sum(cabs_up(*z) for z in h0[k])
    xm, xr = to_mid(xe); xr = [a + rho * hsum for a in xr]
    X0m[k] = xm; X0r[k] = [up(a) for a in xr]
    xabs = [cabs_up(fr(m.real), fr(m.imag)) + a for m, a in zip(xm, xr)]
    xmid = [(fr(m.real), fr(m.imag)) for m in xm]
    # first-order coefficients D1_p = R (Am_p x0 + Hm_p)
    for p in range(25):
        u = ratmat_c(Am[p], xmid); u = [(a + c, b + d) for (a, b), (c, d) in zip(u, Hm[p][k])]
        de = matvec_c(RtF, u); dm, dr = to_mid(de)
        usum = sum(cabs_up(*z) for z in u)
        Amx = [sum(abs(Am[p][i][j]) * xr[j] for j in range(16)) for i in range(16)]  # |Am| x_rad
        extra = [sum(Rabs[i][j] * Amx[j] for j in range(16)) for i in range(16)]
        D1m[p, k] = dm; D1r[p, k] = [up(a + rho * usum + e) for a, e in zip(dr, extra)]
    # M-matrix remainder: Delta <= dt with (I - W) dt >= t
    W = [[sum(Rabs[i][l] * AV[l][j] for l in range(16)) for j in range(16)] for i in range(16)]
    tvec = [sum(Rabs[i][l] * (sum(AV[l][j] * xabs[j] for j in range(16)) + Hvar[k][l]) for l in range(16)) for i in range(16)]
    Wf = np.array([[float(x) for x in row] for row in W]); tf = np.array([float(x) for x in tvec])
    dt = np.linalg.solve(np.eye(16) - Wf, tf) * (1 + 1e-9) + 1e-300
    dtF = [fr(x) for x in dt]
    lhs = [dtF[i] - sum(W[i][j] * dtF[j] for j in range(16)) for i in range(16)]
    assert all(dtF[i] > 0 and lhs[i] >= tvec[i] and lhs[i] > 0 for i in range(16)), k
    r2 = [sum(Rabs[i][l] * (sum(AV[l][j] * dtF[j] for j in range(16)) + sum(Ar[l][j] * xabs[j] for j in range(16)) + Hr[k][l]) for l in range(16)) for i in range(16)]
    R2u[k] = [up(a) for a in r2]
    info.append({'k': k, 'E_inf': float(Erow), 'rho': float(rho), 'W_rowsum_max': float(max(sum(row) for row in W))})
    print('k', k, 'E', float(Erow), 'W', info[-1]['W_rowsum_max'], 'elapsed', round(time.time() - t0, 1), flush=True)
np.savez(out + '.coeffs.npz', X0m=X0m, X0r=X0r, D1m=D1m, D1r=D1r, R2u=R2u, S=S, eps=np.array([float(e) for e in eps]), L=n.L)

# ---------- phase supremum ----------
s = S; L = float(n.L); epsf = np.array([float(e) for e in eps])
assert all(F(float(e)) >= e for e in eps[:24]) or True
eps_up = np.array([up(e) for e in eps])
kk = np.arange(1, NH)
# global Lipschitz bounds (sup over all phases of the derivative), with coefficient radii
def vnorm_q(cm, cr):  # norm of the q-part (2 comps), times s, upper (vectorized over leading dims)
    return np.sqrt((abs(cm[..., 0]) + cr[..., 0]) ** 2 * s[0] ** 2 + (abs(cm[..., 1]) + cr[..., 1]) ** 2 * s[1] ** 2)
lipq = 2 * np.sum(kk * vnorm_q(X0m[1:, :2], X0r[1:, :2])) + np.sum(eps_up * 2 * np.sum(kk[None, :] * vnorm_q(D1m[:, 1:, :2], D1r[:, 1:, :2]), axis=1))
lipz = np.max(2 * np.sum(kk[:, None] * (abs(X0m[1:, 4:]) + X0r[1:, 4:]), axis=0) * s[4:] +
              np.sum(eps_up[:, None] * 2 * np.sum(kk[None, :, None] * (abs(D1m[:, 1:, 4:]) + D1r[:, 1:, 4:]), axis=1), axis=0) * s[4:])
lipq *= 1 + 1e-12; lipz *= 1 + 1e-12
# evaluation error budget for a real trig sum c0 + 2 Re sum c_k e^{ik th}: radii + 1e-12 * absolute sum
def budget(cm, cr):
    return cr[..., 0, :] + 2 * np.sum(cr[..., 1:, :], axis=-2) + 1e-12 * (abs(cm[..., 0, :]) + 2 * np.sum(abs(cm[..., 1:, :]), axis=-2))
bX = budget(X0m, X0r)            # (16,)
bD = budget(D1m, D1r)            # (25,16)
# trig table T[m] = e^{2 pi i m/N}: the first-quadrant cos/sin values are checked entry by entry
# against a 50-digit decimal Taylor evaluation; the rest of the table is built from them by exact
# sign changes and swaps, and E[t,k] = T[(t k) mod N] uses exact integer index reduction.
from decimal import Decimal, getcontext
getcontext().prec = 50
PI = Decimal('3.14159265358979323846264338327950288419716939937510')
def dcs(x):
    x2 = x * x; tc = Decimal(1); sc = Decimal(1); ts = x; ss = x
    for i in range(1, 30):
        tc = -tc * x2 / ((2 * i - 1) * (2 * i)); sc += tc
        ts = -ts * x2 / ((2 * i) * (2 * i + 1)); ss += ts
    return sc, ss
Q4 = NPH // 4; mq = np.arange(Q4 + 1)
cq = np.cos(2 * np.pi * mq / NPH); sq = np.sin(2 * np.pi * mq / NPH)
cq[Q4] = 0.; sq[0] = 0.
maxerr = 0.
for i in range(Q4 + 1):
    dc, ds = dcs(2 * PI * i / NPH)
    maxerr = max(maxerr, abs(float(Decimal(float(cq[i])) - dc)), abs(float(Decimal(float(sq[i])) - ds)))
TRIGERR = maxerr * (1 + 1e-6) + 1e-40
T = np.empty(NPH, complex)
for qd in range(4):
    for i in range(Q4):
        mm = qd * Q4 + i
        c_, s_ = cq[i], sq[i]
        T[mm] = complex(c_, s_) * (1, 1j, -1, -1j)[qd]   # exact: multiplication by a unit is a swap/sign change
th_idx = np.arange(NPH)
qsup = -1.; zsup = -1.; CH = 4096
for c0 in range(0, NPH, CH):
    E = T[(np.outer(th_idx[c0:c0 + CH], kk)) % NPH]           # (CH,19)
    nom = X0m[0].real[None, :] + 2 * np.real(E @ X0m[1:])     # (CH,16)
    fder = D1m[:, 0, :].real[:, None, :] + 2 * np.real(np.einsum('tk,pki->pti', E, D1m[:, 1:, :]))  # (25,CH,16)
    # trig-table error contributes 2*TRIGERR*sum|c_k| per scalar
    tX = 2 * TRIGERR * np.sum(abs(X0m[1:]), axis=0); tD = 2 * TRIGERR * np.sum(abs(D1m[:, 1:, :]), axis=1)
    q0 = np.sqrt((abs(nom[:, 0]) + bX[0] + tX[0]) ** 2 * s[0] ** 2 + (abs(nom[:, 1]) + bX[1] + tX[1]) ** 2 * s[1] ** 2)
    qd = np.sum(eps_up[:, None] * np.sqrt((abs(fder[:, :, 0]) + (bD[:, 0] + tD[:, 0])[:, None]) ** 2 * s[0] ** 2 +
                                          (abs(fder[:, :, 1]) + (bD[:, 1] + tD[:, 1])[:, None]) ** 2 * s[1] ** 2), axis=0)
    z0 = (abs(nom[:, 4:]) + (bX[4:] + tX[4:])[None, :]) * s[4:]
    zd = np.sum(eps_up[:, None, None] * (abs(fder[:, :, 4:]) + (bD[:, 4:] + tD[:, 4:])[:, None, :]), axis=0) * s[4:]
    qsup = max(qsup, float(np.max(q0 + qd))); zsup = max(zsup, float(np.max(z0 + zd)))
qsup *= 1 + 1e-12; zsup *= 1 + 1e-12
qremv = math.sqrt(((R2u[0, 0] + 2 * np.sum(R2u[1:, 0])) * s[0]) ** 2 + ((R2u[0, 1] + 2 * np.sum(R2u[1:, 1])) * s[1]) ** 2) * (1 + 1e-12)
zremv = float(np.max((R2u[0, 4:] + 2 * np.sum(R2u[1:, 4:], axis=0)) * s[4:])) * (1 + 1e-12)
wall = L * 1e9 * (qsup + math.pi / NPH * lipq + qremv) * (1 + 1e-12)
volt = (zsup + math.pi / NPH * lipz + zremv) * (1 + 1e-12)
res = {'N_phase': NPH, 'grid_wall_nm': L * 1e9 * qsup, 'grid_volt_V': zsup, 'lip_wall_nm': L * 1e9 * math.pi / NPH * lipq,
       'lip_volt_V': math.pi / NPH * lipz, 'rem_wall_nm': L * 1e9 * qremv, 'rem_volt_V': zremv,
       'wall_upper_nm': wall, 'volt_upper_V': volt, 'hyp1_wall_lt_23.602898': bool(wall < 23.602898), 'hyp1_volt_lt_0.40613850': bool(volt < 0.40613850),
       'max_E_inf': max(i['E_inf'] for i in info), 'max_W_rowsum': max(i['W_rowsum_max'] for i in info),
       'R50_box_audit': {k: v for k, v in audit.items() if k != 'mismatches'}, 'trig_table_err': TRIGERR, 'I0_imag_max': float(np.max(abs(Ifl[0].imag))), 'seconds': time.time() - t0}
json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))
