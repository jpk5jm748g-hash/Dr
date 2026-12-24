"""Rigorous ball-arithmetic enclosure (Arb, via python-flint) of the R5 two-layer
Sommerfeld projected impedances Z11 and Z21(D) of the Wardenclyffe study (book p. 5378-5382),
and of the R5 resistive and R6 complex-load optima derived from them.
Usage: python3 sommerfeld_arb.py D [exact|codata] -> writes result_D<D>_<mode>.json
"""
import sys, json, time

def model(N):
    """N: backend namespace with constants/constructors: N.c(x) complex const, N.r(x) real const,
    N.pi, N.exp(z), N.sqrt(z, analytic), N.j0(z), N.phi1(z), N.phi2(z)."""
    pi = N.pi
    c0 = N.r(299792458)
    mu0 = N.r(4) * pi * N.r(10) ** -7 if N.mu0 is None else N.mu0
    eps0 = 1 / (mu0 * c0 * c0)
    w = 2 * pi * N.r(100000)
    k0sq = w * w * mu0 * eps0
    k0 = N.rsqrt(k0sq)
    s, h, l, d = N.r(1), N.r(2), N.r(10), N.r(20)
    e1 = eps0 * 10 + N.i * N.r(1) / 1000 / w
    e2 = eps0 * 15 + N.i * N.r(2) / 100 / w
    k1sq = w * w * mu0 * e1
    k2sq = w * w * mu0 * e2
    I = N.i
    def A(k):  # 2(1-e^{ikl}+ikl)/k^2 = 2 l^2 phi2(ikl)
        return 2 * l * l * N.phi2(I * k * l)
    def F(k):  # e^{ikh}(e^{ikl}-1)/(ik) = e^{ikh} l phi1(ikl)
        return N.exp(I * k * h) * l * N.phi1(I * k * l)
    def bracket(qsq, kz0, an):
        kz1 = I * N.sqrt(qsq - k1sq, an)
        kz2 = I * N.sqrt(qsq - k2sq, an)
        r01 = (e1 * kz0 - eps0 * kz1) / (e1 * kz0 + eps0 * kz1)
        r12 = (e2 * kz1 - e1 * kz2) / (e2 * kz1 + e1 * kz2)
        E = N.exp(2 * I * kz1 * d)
        reff = (r01 + r12 * E) / (1 + r01 * r12 * E)
        return A(kz0) + reff * F(kz0) ** 2
    def f_theta(D):
        def f(th, an):
            q = k0 * N.sin(th); kz0 = k0 * N.cos(th); qsq = q * q
            return qsq * q * N.j0(q * D) * N.exp(-s * s * qsq) * bracket(qsq, kz0, an)
        return f
    def f_t(D):
        def f(t, an):
            qsq = k0sq + t * t; kz0 = I * t
            return -I * qsq * N.j0even(qsq, D) * N.exp(-s * s * qsq) * bracket(qsq, kz0, an)
        return f
    pre = w * mu0 / (4 * pi * k0sq)
    T = N.rsqrt(N.r(81) - k0sq)   # t-cut corresponds to q = Q = 9
    return dict(pre=pre, f_theta=f_theta, f_t=f_t, T=T, k0=k0, w=w, pi=pi)

def optima(Z11, Z21, sqrt):
    # R5 resistive optimum (Theorem 9.1, reciprocal: Z12=Z21)
    A = Z11.real; z = Z11; Dd = Z21 * Z21
    q0 = A * (z.real ** 2 + z.imag ** 2) - (Dd.real * z.real + Dd.imag * z.imag)
    B = 2 * A * z.real - Dd.real
    U = Z21.real ** 2 + Z21.imag ** 2
    rL = sqrt(q0 / A); eta = U / (B + 2 * sqrt(A * q0))
    # R6 complex optimum (Theorem 19.1)
    a6 = Z11.real; ww = Z21.real; y = Z21.imag
    p = a6 * a6 - ww * ww; qq = a6 * a6 + y * y
    rs = sqrt(p * qq) / a6; xs = ww * y / a6 - Z11.imag
    es = (sqrt(qq) - sqrt(p)) / (sqrt(qq) + sqrt(p))
    return dict(RL=rL, eta_res_pct=100 * eta, r_star=rs, x_star=xs, eta_cplx_pct=100 * es)

# ---------------- Arb backend ----------------
def arb_backend(prec=256, codata=False):
    from flint import arb, acb, ctx
    ctx.prec = prec
    class N: pass
    N.pi = arb.pi()
    N.r = lambda x: arb(x)
    N.i = acb(0, 1)
    N.mu0 = arb('1.25663706212e-6') if codata else None
    N.rsqrt = lambda x: x.sqrt()
    N.exp = lambda z: z.exp()
    N.sin = lambda z: z.sin()
    N.cos = lambda z: z.cos()
    def sqrt_(z, an):
        return acb(z).sqrt(analytic=an)
    N.sqrt = sqrt_
    N.j0 = lambda z: acb(z).bessel_j(0)
    def j0even(qsq, D):
        # J0(D*sqrt(qsq)) is entire in qsq; J0 even => branch of sqrt irrelevant for the value
        return (acb(qsq).sqrt() * D).bessel_j(0)
    N.j0even = j0even
    fact = [arb(1)]
    for n in range(1, 80): fact.append(fact[-1] * n)
    def series(z, shift, K=60):
        # sum_{n>=0} z^n/(n+shift)!  for |z|<=1, tail <= 2|z|^K/(K+shift)!
        s = acb(0); t = acb(1)
        for n in range(K):
            s += t / fact[n + shift]; t *= z
        err = 2 / fact[K + shift]
        return s + acb(arb(0, err), arb(0, err))
    def phi(z, shift):
        z = acb(z)
        if abs(z).upper() <= 1:
            return series(z, shift)
        if shift == 1: return (z.exp() - 1) / z
        return (z.exp() - 1 - z) / (z * z)
    N.phi1 = lambda z: phi(z, 1)
    N.phi2 = lambda z: phi(z, 2)
    return N, arb, acb

def run(D, codata=False):
    N, arb, acb = arb_backend(codata=codata)
    assert abs(float(acb(1).bessel_j(0).real.mid()) - 0.7651976865579666) < 1e-15
    M = model(N)
    def integ(f, a, b):
        return acb.integral(f, a, b, rel_tol=arb(2) ** -90, abs_tol=arb(2) ** -110,
                            eval_limit=10 ** 7, deg_limit=200)
    tail_rad = arb('1.2231e-28')     # Theorem 17.1 bound, certified rigorously (R_Q <= 1.0111715)
    out = {}
    for name, Dv in (('Z11', 0), ('Z21', D)):
        Dv = arb(Dv)
        It = integ(M['f_theta'](Dv), arb(0), M['pi'] / 2)
        Itt = integ(M['f_t'](Dv), arb(0), M['T'])
        Z = M['pre'] * (It + Itt)
        Z = Z + acb(arb(0, tail_rad), arb(0, tail_rad))
        out[name] = Z
    opt = optima(out['Z11'], out['Z21'], lambda x: x.sqrt())
    opt['L_star_H'] = opt['x_star'] / M['w']
    res = {k: (v.real.str(25, radius=True), v.imag.str(25, radius=True)) for k, v in out.items()}
    res.update({k: v.str(20, radius=True) for k, v in opt.items()})
    return res

if __name__ == '__main__':
    D = int(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else 'exact'
    t0 = time.time()
    r = run(D, codata=(mode == 'codata')); r['D'] = D; r['mu0'] = mode
    r['seconds'] = time.time() - t0
    json.dump(r, open('result_D%d_%s.json' % (D, mode), 'w'), indent=1)
    print(json.dumps(r, indent=1))
