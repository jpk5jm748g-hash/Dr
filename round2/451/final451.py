#!/usr/bin/env python3
"""451, part 2: small-gain closure of the validated tube and the verdict.
usage: final451.py <model.txt> <cert451.json> <out.json> [delta = 0.005]

Error e = x - x~ of the exact solution x against the Hermite interpolant x~ (cert451.c) satisfies, for ANY real
comparison matrix A~ (here: the exact linear part with the heave/pitch stiffness H_mid = centre of the enclosed
range of dg/dq, rounded to floats),
    e' = A~ e + B (phi(q~+e) - phi(q~)) + dA e - r,   e(0) = 0,   phi(q) = H_mid q - g(q),   B = diag(1/m) on v,
    |phi(q~+e) - phi(q~)| <= Lam |e_q|  (Lam_ij = sup |H_mid,ij - dg_i/dq_j| over the boxes, from cert451),
    dA = (true linear part) - A~ (rounding of d/m, w/m, om^2: |dA| <= 2u|A~| entrywise).
Variation of constants and |e_q| <= EPS (bootstrap) give, componentwise,
    sup_t |e_q| <= Gam Lam sup|e_q| + R rho + R |dA| E_all,   R_im = int_0^T |(C e^{A~ tau})_im| d tau,
Gam = R B, E_all a bound of all components of e.  If the spectral radius of Gam Lam < 1:
    sup|e_q| <= (I - Gam Lam)^{-1} (R rho + R |dA| E_all)  =: eps,  and eps <= EPS closes the bootstrap.
R is computed by propagating the two adjoint rows y' = A~^T y, y(0) = e_0, e_1, with a Taylor propagator, in the
norm |y|_P = sqrt(y^T P y) in which the flow is non-expansive (P from a Lyapunov solve; A~P + PA~^T <= 0 and
P >= l I are VERIFIED by Gershgorin after an approximate congruence, with a priori rounding bounds).  The integral
of |y_m| over each step is bounded by delta*(max of the two node values + propagation error) + delta^3/8 sup|y_m''|.
The final 2x2 closure is done in exact rational arithmetic on upward-rounded floats.
Certified (exit 0): bootstrap closes, every line taut on every step box -> no slack on [0, T] for the exact model,
with the continuous-time line-tension range printed."""
import sys, json, math
from fractions import Fraction as F
import numpy as np, scipy.linalg as sl
u = 2.0 ** -53
def gam(k): return k * u / (1 - k * u)


def load_model(p):
    L = open(p).read().split('\n'); n, nf = map(int, L[0].split())
    m0, m1, d0, d1, K0, K1, a, pret, kl = map(float, L[1].split())
    rad = [L[2 + nf + j].split() for j in range(n)]
    w = np.array([float(r[0]) for r in rad]); om = np.array([float(r[1]) for r in rad]); ga = np.array([float(r[2]) for r in rad]); ix = np.array([int(r[3]) for r in rad])
    return dict(n=n, m=np.array([m0, m1]), d=np.array([d0, d1]), w=w, om=om, ga=ga, ix=ix, pret=pret)


def build_A(M, Hm):
    n = M['n']; N = 4 + 2 * n; m, d = M['m'], M['d']; A = np.zeros((N, N))
    A[0, 2] = A[1, 3] = 1
    for i in range(2):
        A[2 + i, 2 + i] = -d[i] / m[i]
        for j in range(2): A[2 + i, j] = -Hm[i, j] / m[i]
    for j in range(n):
        A[2 + M['ix'][j], 4 + n + j] = -M['w'][j] / m[M['ix'][j]]
        A[4 + j, 4 + n + j] = 1; A[4 + n + j, 2 + M['ix'][j]] = 1; A[4 + n + j, 4 + n + j] = -2 * M['ga'][j]; A[4 + n + j, 4 + j] = -M['om'][j] ** 2
    return A


def gersh_pd(S, E):
    """S symmetric float, E >= |S_exact - S| entrywise: return a lower bound of lambda_min(S_exact) (Gershgorin)."""
    off = np.abs(S).sum(axis=1) - np.abs(np.diag(S)) + E.sum(axis=1)
    return float(np.min(np.diag(S) - off) * (1 - 4 * u) - 1e-300)


def verify_pd(Mx, Emx):
    """lower bound of lambda_min(Mx_exact) via congruence X Mx X^T ~ I (X = inv(chol)) and Gershgorin."""
    n = Mx.shape[0]; Lc = np.linalg.cholesky(Mx); X = np.linalg.inv(Lc)
    Bm = X @ Mx @ X.T; aX = np.abs(X)
    Eb = gam(2 * n + 2) * (aX @ np.abs(Mx) @ aX.T) + aX @ Emx @ aX.T
    lb = gersh_pd((Bm + Bm.T) / 2, Eb + np.abs(Bm - Bm.T) / 2)
    if lb <= 0: return None
    # lambda_min(Mx) >= lb / ||X||^2 ... use sigma_max(X) <= ||X||_F
    return lb / float(np.linalg.norm(X, 'fro') ** 2 * (1 + 1e-12))


def main():
    M = load_model(sys.argv[1]); C = json.load(open(sys.argv[2])); delta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.005
    n = M['n']; N = 4 + 2 * n; T = C['T']; m = M['m']
    rep = dict(item='451', label='interval (validated a posteriori tube; binary64 with outward widening, libm <= 16 ulp)',
               pretension=M['pret'], h=C['h'], T=T, eps_q_apriori=C['eps_q'], taut_ok=bool(C['taut_ok']), interval_flags=C['interval_flags'])
    dg = np.array(C['dg'])                                   # [i][j] = [lo, hi] of dg_i/dq_j over all boxes
    Hm = (dg[:, :, 0] + dg[:, :, 1]) / 2; Hm = (Hm + Hm.T) / 2
    Lam = np.maximum(np.abs(dg[:, :, 0] - Hm), np.abs(dg[:, :, 1] - Hm)) * (1 + 1e-12) + np.abs(Hm) * 4 * u
    A = build_A(M, Hm)
    # Lyapunov metric
    P = sl.solve_continuous_lyapunov(A, -np.eye(N)); P = (P + P.T) / 2
    S = -(A @ P + P @ A.T); aA, aP = np.abs(A), np.abs(P)
    ES = gam(N + 2) * (aA @ aP + aP @ aA.T) * 2 + np.abs(S - S.T) / 2
    sl_lb = gersh_pd((S + S.T) / 2, ES)
    rep['metric_dissipation_lower'] = sl_lb
    if not sl_lb > 0:
        rep['verdict'] = 'NOT CERTIFIED: Lyapunov metric check failed'; json.dump(rep, open(sys.argv[3], 'w'), indent=1); print(rep); sys.exit(1)
    lam_est = float(np.linalg.eigvalsh(P).min()); ell = 0.5 * lam_est
    lb = verify_pd(P - ell * np.eye(N), gam(4) * np.abs(P) + 2 * u * ell * np.eye(N))
    if lb is None:
        rep['verdict'] = 'NOT CERTIFIED: P > 0 check failed'; json.dump(rep, open(sys.argv[3], 'w'), indent=1); print(rep); sys.exit(1)
    ellP = ell * (1 - 1e-12); lamP = float(np.abs(P).sum(axis=1).max()) * (1 + 1e-12)       # l I <= P, lambda_max(P) <= lamP
    rep['P_bounds'] = [ellP, lamP]
    # Taylor propagator for A^T, computed in extended precision (numpy longdouble) and rounded to binary64
    ul = float(np.finfo(np.longdouble).eps) / 2
    At = A.T.copy(); nA = float(np.linalg.norm(At, 'fro')) * (1 + 1e-12); x = nA * delta; p = 10
    assert x < 0.5
    AtL = At.astype(np.longdouble); MpL = np.eye(N, dtype=np.longdouble); term = np.eye(N, dtype=np.longdouble)
    for k in range(1, p + 1): term = (term @ AtL) * np.longdouble(delta / k); MpL = MpL + term
    Mp = MpL.astype(np.float64)
    trunc = x ** (p + 1) / math.factorial(p + 1) / (1 - x / (p + 2))           # ||e^{A^T d} - Taylor poly||_2
    roundL = 2 * (p + 1) * (N + 2) ** 2 * (ul / (1 - (N + 2) * ul)) * math.exp(x)  # extended-precision evaluation
    conv = u * float(np.linalg.norm(Mp, 'fro')) * (1 + 1e-12)                  # rounding to binary64
    dMa = trunc + roundL + conv; aM = float(np.linalg.norm(np.abs(Mp), 'fro'))
    A2 = At @ At; aA2 = np.abs(At) @ np.abs(At); EA2 = gam(N) * aA2                # |fl(A^T A^T) - (A^T)^2|
    A3n = np.sqrt(((aA2 @ np.abs(At)) ** 2).sum(axis=1)) * (1 + 1e-12)          # >= |row_m((A^T)^3)|_2
    sqP = math.sqrt(lamP); isql = 1 / math.sqrt(ellP)
    Y = np.zeros((N, 2)); Y[0, 0] = 1; Y[1, 1] = 1
    R = np.zeros((2, N)); err = np.zeros(2); nsteps = int(math.ceil(T / delta))
    Zc = np.abs(A2 @ Y) + EA2 @ np.abs(Y) + gam(N) * aA2 @ np.abs(Y)
    for s in range(nsteps):
        Yn = Mp @ Y
        ny = np.linalg.norm(Y, axis=0)
        errn = err + sqP * (dMa * ny + gam(N) * aM * ny)                           # P-norm error, non-expansive flow
        yPn = np.sqrt(np.abs(np.einsum('ik,ij,jk->k', Y, P, Y))) * (1 + 1e-10) + gam(N) * np.sqrt(np.einsum('ik,ij,jk->k', np.abs(Y), np.abs(P), np.abs(Y)))
        ybound = (yPn + err) * isql                                                 # >= |y(tau)|_2 on the step
        Zn = np.abs(A2 @ Yn) + EA2 @ np.abs(Yn) + gam(N) * aA2 @ np.abs(Yn)        # >= |(A^T)^2 y~| at the next node
        ab = np.maximum(np.abs(Y), np.abs(Yn)) + (errn * isql)[None, :]           # |y_m| at both nodes (upper)
        ypp = np.maximum(Zc, Zn) + A3n[:, None] * (delta * ybound)[None, :] + (np.sqrt((aA2 ** 2).sum(axis=1))[:, None] * (errn * isql)[None, :])
        R += (delta * ab + delta ** 3 / 8 * ypp).T
        Y = Yn; err = errn; Zc = Zn
    R *= (1 + 1e-9)
    rep['propagation_error_P'] = list(map(float, err))
    Gam = R[:, 2:4] / m[None, :] * (1 + 2 * u)
    rho = np.array(C['rho'])
    # |dA| e term: |e|_P <= T (|B Lam eps|_P + |rho|_P) / (1 - T |dA|_P)   (non-expansive flow, crude)
    dA = 2 * u * np.abs(A); nd = float(np.linalg.norm(dA, 'fro')) * math.sqrt(lamP / ellP)
    epsq = np.array(C['eps_q'])
    Bl = np.zeros(N); Bl[2:4] = (Lam @ epsq) / m
    Eall_P = T * sqP * (np.linalg.norm(Bl) + np.linalg.norm(rho)) / (1 - T * nd); assert T * nd < 0.5
    extra = R @ (dA @ np.full(N, Eall_P * isql))
    b = R @ rho + extra
    # exact rational 2x2 closure
    up_ = lambda z: F(float(np.nextafter(z, np.inf)))
    G = [[up_(Gam[i, j]) for j in range(2)] for i in range(2)]; Lm = [[up_(Lam[i, j]) for j in range(2)] for i in range(2)]
    GL = [[sum(G[i][k] * Lm[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    tr = GL[0][0] + GL[1][1]; det = GL[0][0] * GL[1][1] - GL[0][1] * GL[1][0]
    # spectral radius < 1 for a nonnegative 2x2: (1 - a)(1 - d) - bc > 0 and a < 1, d < 1
    ok_sr = GL[0][0] < 1 and GL[1][1] < 1 and (1 - GL[0][0]) * (1 - GL[1][1]) - GL[0][1] * GL[1][0] > 0
    rep.update(Gamma=Gam.tolist(), Lambda=Lam.tolist(), H_mid=Hm.tolist(), small_gain=[[float(z) for z in r] for r in GL], spectral_radius_lt_1=bool(ok_sr),
               rho_q_v=list(map(float, rho[:4])), rho_max_radiation=float(rho[4:].max()), b=list(map(float, b)))
    if not ok_sr:
        rep['verdict'] = 'NOT CERTIFIED: small-gain condition fails'; json.dump(rep, open(sys.argv[3], 'w'), indent=1); print(json.dumps(rep, indent=1)); sys.exit(1)
    a_, b_, c_, d_ = 1 - GL[0][0], -GL[0][1], -GL[1][0], 1 - GL[1][1]; D = a_ * d_ - b_ * c_
    bb = [up_(b[0]), up_(b[1])]
    eps = [(d_ * bb[0] - b_ * bb[1]) / D, (-c_ * bb[0] + a_ * bb[1]) / D]
    closes = eps[0] <= F(epsq[0]) and eps[1] <= F(epsq[1])
    rep['eps_q_closed'] = [float(eps[0]), float(eps[1])]; rep['bootstrap_closes'] = bool(closes)
    Tl = C['T_lines']; rep['T_lines_enclosure_N'] = Tl
    rep['continuous_min_line_tension_N'] = [min(t[0] for t in Tl), None]
    rep['continuous_max_line_tension_upper_N'] = max(t[1] for t in Tl)
    rep['sampled_min_max_N'] = [C['sampled_T_min'], C['sampled_T_max']]
    cert = closes and C['taut_ok'] and C['interval_flags'] == 0 and C['q0_abs_max'] < C['a']
    rep['verdict'] = ('CERTIFIED: no line goes slack on [0, %g] s in the exact reduced model; every line tension stays in its '
                      'enclosure (min >= %.1f N, max <= %.1f N)' % (T, min(t[0] for t in Tl), max(t[1] for t in Tl))) if cert else 'NOT CERTIFIED'
    json.dump(rep, open(sys.argv[3], 'w'), indent=1); print(json.dumps({k: v for k, v in rep.items() if k not in ('Gamma',)}, indent=1))
    sys.exit(0 if cert else 1)


if __name__ == '__main__':
    main()
