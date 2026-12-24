"""005 directed-rounding replay helpers (used by q30s.py when DR=1).

Removes the two computational allowances of the Q30 winding runs:
  (a) the relative margin 1e-8 on spectral norms taken from LAPACK eigensolvers / SVD, and
  (b) the allowance EPS = 1e-14 for the complex binary64 evaluation of h_s, alpha, beta, (z + a_s) g.

(a) vlmax(H, extra) returns an upper bound for lambda_max of EVERY Hermitian matrix within spectral distance `extra`
    of the float matrix H.  The eigensolver only proposes a shift mu; the bound is then PROVED by a floating Cholesky
    factor L of C = mu I - Hs - delta I and an enclosure of the residual R' = C - L L^H:
        mu I - Hs = L L^H + (R' + D),  D = diag(mu - Hs_ii - C_ii) >= delta_lo,  ||R'||_2 <= ||R'||_inf <= r_up,
    so mu I - Hs is positive semidefinite as soon as delta_lo >= r_up.  The residual enclosure uses only the a priori
    bound for a floating matrix product (|fl(L L^H) - L L^H| <= gamma |L||L|^H elementwise; Higham, Accuracy and
    Stability of Numerical Algorithms, 2nd ed., Lemma 3.1, Sec. 3.5 (real) and Lemma 3.5 / Sec. 3.6 (complex),
    valid for any order of summation and with or without FMA) and the row sums |L|(|L|^H e), so no backward-error
    constant of LAPACK enters.  If the factorisation fails three times the Gershgorin bound (max row sum of |Hs|)
    is returned, which is always valid.
(b) eval_exact(z, ...) evaluates h_s, alpha, beta, (z + a_s) g exactly in rationals at the float point z (with the
    exact model constants a_s = 1/500, a_r, g = 4/25), and returns the moduli of the differences to the binary64
    values the code actually uses, rounded upwards.  This replaces EPS by an exact per-point error.
"""
import math
import numpy as np
from fractions import Fraction as F

u = 2.0 ** -53


def gam(n):
    return n * u / (1 - n * u)


def up(x, k=2):
    """x rounded outwards by k ulps (x >= 0)."""
    for _ in range(k): x = np.nextafter(x, np.inf)
    return float(x)


# ------------------------------------------------------------------------- (a) verified lambda_max
def _rowsum_up(M):
    n = M.shape[1]
    return np.abs(M).sum(axis=1) * (1 + gam(n + 1))


def vlmax(H, extra=0.0):
    """Upper bound for lambda_max(Hex), Hex Hermitian with ||Hex - H||_2 <= extra (H float, ~Hermitian)."""
    n = H.shape[0]; cplx = np.iscomplexobj(H)
    Hs = 0.5 * (H + H.conj().T)                     # exactly Hermitian in floating point (fl(a+b) = fl(b+a))
    nHF = np.linalg.norm(H, 'fro') * (1 + gam(n * n + 1))
    extra = extra + 2 * u * nHF                      # ||Hs - (H + H^H)/2||_2 <= u ||H||_F (rounding of the sum/2)
    cg = 2 * gam(n + 4) if cplx else gam(n + 1)       # product constant (complex: Higham Lemma 3.5, sqrt2*gamma_2/term)
    lt = float(np.linalg.eigvalsh(Hs).max())
    dg = np.real(np.diag(Hs))
    scale = max(abs(lt), float(np.abs(dg).max()), 1e-300)
    for rel in (1e-10, 1e-8, 1e-6):
        mu = lt + 2 * rel * scale; dl = rel * scale
        C = -Hs.copy()
        cd = (mu - dl) - dg                           # floating diagonal of C
        C[np.diag_indices(n)] = cd
        # exact D_ii = mu - Hs_ii - C_ii >= dl - (rounding of mu - dl and of the subtraction)
        Dlo = dl - 4 * u * (abs(mu) + dl + np.abs(dg) + np.abs(cd))
        try:
            L = np.linalg.cholesky(C)
        except np.linalg.LinAlgError:
            continue
        Rp = C - L @ L.conj().T
        aL = np.abs(L)
        r_up = (np.abs(Rp).sum(axis=1) * (1 + u) * (1 + gam(n + 1))
                + cg * (aL @ (aL.T @ np.ones(n))) * (1 + gam(2 * n + 2))
                + u * _rowsum_up(C))                  # rounding of the subtraction C - fl(L L^H)
        if float(Dlo.min()) - float(r_up.max()) * (1 + 4 * u) >= 0:
            return up((mu + extra) * (1 + 4 * u))
    g = float(_rowsum_up(Hs).max())                    # Gershgorin: always valid
    return up((g + extra) * (1 + 4 * u))


def vnorm2_sym(A, extra=0.0):
    """Upper bound for ||Aex||_2, Aex real symmetric with ||Aex - A||_2 <= extra."""
    return max(vlmax(A, extra), vlmax(-A, extra))


def vnorm2(M, nMF):
    """Upper bound for the spectral norm of the float matrix M (nMF >= ||M||_F)."""
    n = M.shape[1]; cplx = np.iscomplexobj(M)
    H = M.conj().T @ M
    cg = 2 * gam(M.shape[0] + 4) if cplx else gam(M.shape[0] + 1)
    lam = vlmax(H, cg * nMF * nMF * (1 + 4 * u))      # ||fl(M^H M) - M^H M||_2 <= cg || |M|^H |M| ||_2 <= cg ||M||_F^2
    return up(math.sqrt(max(lam, 0.0)) * (1 + 2 * u))


# ------------------------------------------------------------------------- (b) exact evaluation errors
def _c(z):
    return (F(z.real), F(z.imag))


def _add(a, b): return (a[0] + b[0], a[1] + b[1])
def _mul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def _div(a, b):
    d = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)
def _r(x): return (F(x), F(0))


def _dist_up(fl, ex):
    dr = F(fl.real) - ex[0]; di = F(fl.imag) - ex[1]; m2 = dr * dr + di * di
    if m2 == 0: return 0.0
    s = math.sqrt(float(m2))
    while F(s) * F(s) < m2: s = float(np.nextafter(s, np.inf))
    return up(s, 1)


def eval_exact(z, hz, a0, b0, zg, asF, arF, gF):
    """Errors |fl - exact| of h_s(z), alpha(z), beta(z), (z + a_s) g at the float point z (exact model constants)."""
    Z = _c(z); A = _r(asF); Ar = _r(arF); one = _r(1)
    zpa = _add(Z, A)
    h = _div(_mul(Z, zpa), _add(one, _mul(A, Z)))
    al = _div(_r(asF - arF), _add(Z, Ar))
    be = _div(_mul(_mul(_mul(_r(asF - arF), Z), Z), zpa), _mul(_add(one, _mul(Ar, Z)), _add(one, _mul(A, Z))))
    g_ = _mul(zpa, _r(gF))
    return _dist_up(hz, h), _dist_up(a0, al), _dist_up(b0, be), _dist_up(zg, g_)
