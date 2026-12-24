"""Rigorous (Arb ball) enclosure of the Table 14 open-slab integrals, MicroLED R13 p. 7602-7603.
eps1=(2.4+0.02i)^2, eps_o=1, d=0.65, sigma=0.7, K=16; equal TE/TM average, measure kappa dkappa/(2 pi).
Pin = Re[ J^2 (1+b) / (4 Y1 (1-b)) ],  Pout = Re(Yo)|Ed|^2  (Eqs. 56-61).
Mode --float runs the same code with Python complex numbers (local logic test)."""
import sys, json, time
FLOAT = '--float' in sys.argv
if not FLOAT:
    from flint import acb, arb, ctx
    ctx.prec = 160
T0 = time.time()
def C(x):
    return complex(x) if FLOAT else acb(x)
def csqrt(z, an):
    if FLOAT:
        import cmath; return cmath.sqrt(z)
    return z.sqrt(analytic=an)
def cexp(z):
    if FLOAT:
        import cmath; return cmath.exp(z)
    return z.exp()
I = C(1j) if FLOAT else acb(0, 1)
if FLOAT:
    e1 = (2.4+0.02j)**2; d = 0.65; s2 = 0.49; PI = 3.141592653589793
else:
    e1 = acb(arb('2.4'), arb('0.02'))**2; d = arb('0.65'); s2 = arb('0.49'); PI = arb.pi()
def ko_of(k, an, side):          # side 0: kappa<1, principal sqrt(1-k^2); side 1: kappa>1, i sqrt(k^2-1)
    return csqrt(1 - k*k, an) if side == 0 else I*csqrt(k*k - 1, an)
def parts(k, an, side, conjp):
    """conjp=False: physical quantities; conjp=True: the analytic function equal to conj(.) on the real axis."""
    E1 = e1.conjugate() if conjp else e1
    k1 = csqrt(E1 - k*k, an)                  # Im>=0 branch for E1=e1 (Im(e1-k^2)>0); conj branch for conj(e1)
    ko = ko_of(k, an, side)
    if conjp and side == 1: ko = -ko           # conj(i t) = -i t for real t
    ph = cexp((-I if conjp else I)*k1*d)
    J = cexp(-s2*k*k/2)
    out = {}
    for pol in ('TE', 'TM'):
        if pol == 'TE':
            Y1 = k1; r = (k1 - ko)/(k1 + ko)
        else:
            Y1 = E1/k1; r = (E1*ko - k1)/(E1*ko + k1)
        b = r*ph*ph
        A = -J/(2*Y1*(1 - b))
        out[pol] = (Y1, r, b, A, ko, ph)
    return out
def f_in(k, an, side):
    p = parts(k, an, side, False); J = cexp(-s2*k*k/2); tot = 0
    for pol in ('TE', 'TM'):
        Y1, r, b, A, ko, ph = p[pol]
        tot = tot + J*J*(1 + b)/(4*Y1*(1 - b))
    return tot/2*k/(2*PI)
def f_out(k, an):                  # kappa in [0,1): Re Yo = ko (TE), 1/ko (TM): ko real >0 there
    p = parts(k, an, 0, False); q = parts(k, an, 0, True); tot = 0
    for pol in ('TE', 'TM'):
        Y1, r, b, A, ko, ph = p[pol]; Y1c, rc, bc, Ac, koc, phc = q[pol]
        Ed = (1 + r)*A*ph; Edc = (1 + rc)*Ac*phc
        if pol == 'TE':
            tot = tot + ko*Ed*Edc
        else:   # (1+r) = 2 e1 ko/(e1 ko + k1): Ed*Edc/ko analytic
            Ed2 = 2*e1*A*ph/(e1*ko + (p['TE'][0])); Ed2c = 2*e1.conjugate()*Ac*phc/(e1.conjugate()*koc + q['TE'][0])
            tot = tot + ko*Ed2*Ed2c
    return tot/2*k/(2*PI)
def integ(func, a, b):
    if FLOAT:
        from scipy.integrate import quad
        re = quad(lambda x: func(complex(x), False).real, a, b, limit=800, epsabs=1e-16, epsrel=1e-13)[0]
        return re, 0.0
    v = acb.integral(lambda x, an: func(x, an), acb(a), acb(b), rel_tol=arb(2)**-70, abs_tol=arb(2)**-80, eval_limit=10**7, depth_limit=4000)
    return v
def crude(func, a, b):             # |integral over [a,b]| <= (b-a) sup|f| by ball evaluation
    if FLOAT: return 0.0
    ball = acb(arb((arb(a)+arb(b))/2, (arb(b)-arb(a))/2))
    v = func(ball, False)
    return (arb(b)-arb(a))*abs(v)
delta = '1e-24'
res = {}
if FLOAT:
    segs_in = [(0, 1, 0), (1, 1.96944, 1), (1.96944, 2.4, 1), (2.4, 16, 1)]
    S = sum(integ(lambda x, an, sd=sd: f_in(x, an, sd), a, b)[0] for a, b, sd in segs_in)
    E = integ(lambda x, an: f_out(x, an), 0, 1)[0]
    N = integ(lambda x, an: f_out(x, an), 0, 0.5)[0]
    print('float: source %.12f escape %.12f absorption %.12f fraction %.10f NA0.5/src %.10f' % (S, E, S-E, E/S, N/S))
    sys.exit()
one = arb(1); dl = arb(delta)
pieces = [(arb(0), one - dl, 0), (one + dl, arb(2), 1), (arb(2), arb(16), 1)]
S = acb(0)
for a, b, sd in pieces:
    v = integ(lambda x, an, sd=sd: f_in(x, an, sd), a, b); S += v
    print('Pin', a, b, v, round(time.time()-T0, 1), flush=True)
cr = crude(lambda x, an: f_in(x, an, 0), one - dl, one) + crude(lambda x, an: f_in(x, an, 1), one, one + dl)
E = integ(lambda x, an: f_out(x, an), arb(0), one - dl)
crE = crude(lambda x, an: f_out(x, an), one - dl, one)
N = integ(lambda x, an: f_out(x, an), arb(0), arb('0.5'))
tail = arb('9e-54')                       # manuscript Eq. (63)-(64), proved bound on [16, inf)
Sre = S.real + arb(0, cr + tail); Ere = E.real + arb(0, crE)
res = dict(source=Sre.str(radius=True), escape=Ere.str(radius=True), absorption=(Sre-Ere).str(radius=True),
           fraction=(Ere/Sre).str(radius=True), na05_fraction=(N.real/Sre).str(radius=True), seconds=time.time()-T0)
print(json.dumps(res, indent=1)); json.dump(res, open(sys.argv[1], 'w'), indent=1)
