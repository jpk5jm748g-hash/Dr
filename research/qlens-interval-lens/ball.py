"""Midpoint-radius interval arithmetic (balls) on numpy arrays.  Every radius bounds the distance between the stored number and the exact value of the
expression, rounding included.  u = 2^-53; all factors are rounded upwards (complex product error <= sqrt5 u |a||b|, sums of n terms: gamma_n = n u/(1-n u))."""
import numpy as np, math, elem as el
U=2.0**-53; UP=1+2.0**-40; TINY=1e-290
class B:
    __slots__=('m','r'); __array_priority__=100
    def __init__(s,m,r=None): s.m=np.asarray(m); s.r=np.zeros(s.m.shape) if r is None else np.broadcast_to(np.asarray(r,float),s.m.shape)
    def __getitem__(s,i): return B(s.m[i],s.r[i])
    @property
    def shape(s): return s.m.shape
    def up(s): return (np.abs(s.m)*(1+4*U)+s.r)*UP            # upper bound of |x|
    def lo(s): return np.maximum(np.abs(s.m)*(1-4*U)-s.r*UP,0)*(1-4*U)
    def __add__(a,b): b=ball(b); m=a.m+b.m; return B(m,(a.r+b.r+2*U*np.abs(m))*UP)
    __radd__=__add__
    def __neg__(a): return B(-a.m,a.r)
    def __sub__(a,b): return a+(-ball(b))
    def __rsub__(a,b): return ball(b)+(-a)
    def __mul__(a,b):
        b=ball(b); m=a.m*b.m; A,C=np.abs(a.m),np.abs(b.m); return B(m,(A*b.r+a.r*C+a.r*b.r+4*U*A*C)*UP+TINY)
    __rmul__=__mul__
    def inv(a):
        l=a.lo(); assert np.all(l>0); A=np.abs(a.m); return B(1/a.m,(a.r/(A*l)+8*U/A)*UP)
    def __truediv__(a,b): return a*ball(b).inv()
    def __rtruediv__(a,b): return ball(b)*a.inv()
    def conj(a): return B(np.conj(a.m),a.r)
    def T(a): return B(a.m.T,a.r.T)
    def resh(a,*s): return B(a.m.reshape(*s),a.r.reshape(*s))
    def sum(a,axis=None): n=a.m.size if axis is None else a.m.shape[axis]; return B(a.m.sum(axis),(a.r.sum(axis)+(n+4)*2*U*np.abs(a.m).sum(axis))*UP*(1+n*4*U))
def ball(x): return x if isinstance(x,B) else B(x)
def inp(x): x=np.asarray(x); return B(x,U*np.abs(x)*1.0001+TINY)          # decimal constant rounded to nearest
def matmul(a,b):
    a,b=ball(a),ball(b); A,C=np.abs(a.m),np.abs(b.m); n=a.m.shape[-1]; m=a.m@b.m
    return B(m,((A@b.r)+(a.r@(C+b.r))+(n+6)*4*U*(A@C))*UP*(1+n*4*U)+TINY)
def upsq(l):   # upper bound of sum |x|^2 pointwise
    return sum(x.up()**2 for x in l)*(1+40*U)
def usum(x): x=np.asarray(x); return float(np.sum(x))*(1+(x.size+4)*2*U)
def sqrtb(a): m=np.sqrt(a.m); return B(m,(a.r/np.maximum(np.sqrt(np.maximum(np.abs(a.m)-a.r,1e-300)),1e-150)+4*U*np.abs(m))*UP)   # Re>0
def expi(x):   # exp(i x), x ball (complex allowed); exponential, sine and cosine from elem.py, error <= 10u
    m=el.cexp(1j*x.m); A=np.abs(m); return B(m,A*(np.minimum(x.r*UP,1.)*(1+np.minimum(x.r*UP,1.))*UP+12*U))
def gauss(n):
    """nodes and weights from Newton iteration with 50 digits; stored as balls"""
    from decimal import Decimal as D,getcontext; getcontext().prec=50; X=[];W=[]
    for i in range(n):
        x=D(math.cos(math.pi*(i+.75)/(n+.5)))
        for _ in range(8):
            p0,p1=D(1),x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            d=n*(x*p1-p0)/(x*x-1); x-=p1/d
        X.append(-x); W.append(2/((1-x*x)*d*d))
    return inp(np.array([float(x) for x in X])),inp(np.array([float(w) for w in W]))
def legendre(p,x):   # P_0..P_p at balls x
    P=[B(np.ones_like(x.m)),x]
    for k in range(1,p): P.append(((2*k+1)*x*P[k]-k*P[k-1])*inp(1/(k+1)))
    return P[:p+1]
def shapes(p,x):     # functions f, their derivatives g, and the functions P of the finite elements (same order as in certm.shp)
    P=legendre(p,x); one=B(np.ones_like(x.m)); h=.5
    f=[(one-x)*h,(one+x)*h]+[(P[j+1]-P[j-1])/sqrtb(B(np.array(4.*j+2))) for j in range(1,p)]; n=[sqrtb(B(np.array(j+.5))) for j in range(p)]
    g=[B(-.5+0*x.m),B(.5+0*x.m)]+[P[j]*n[j] for j in range(1,p)]; q=[P[j]*n[j] for j in range(p)]
    s=lambda l:B(np.array([a.m for a in l]),np.array([a.r for a in l])); return s(f),s(g),s(q)
def shapes_sup(p,E):
    """suprema of |f|,|g|,|P| on the Bernstein ellipse with |z-1|+|z+1| <= 2E: |P_j| <= P_j(E), because P_j has non-negative Chebyshev coefficients"""
    P=[1.,E]
    for k in range(1,p): P.append(((2*k+1)*E*P[k]-k*P[k-1])/(k+1))
    P=[v*(1+1e-12) for v in P]
    if E<=1: f=[1.,1.]+[2/math.sqrt(4*j+2) for j in range(1,p)]
    else: f=[(1+E)/2]*2+[(P[j+1]+P[j-1])/math.sqrt(4*j+2) for j in range(1,p)]
    return np.array(f)*(1+1e-12),np.array([.5,.5]+[P[j]*math.sqrt(j+.5) for j in range(1,p)])*(1+1e-12),np.array([P[j]*math.sqrt(j+.5) for j in range(p)])*(1+1e-12)
def bessel01(x):
    """J0(x), J1(x), J1(x)/x for real balls: trapezoidal rule for the integral over one period; the error is a sum of J_{N}, J_{2N}.. <= 3 (e x/2N)^N"""
    X=float(np.max(np.abs(x.m)+x.r)); N=4*int(max(12,.7*X+12)); assert (math.e*X/(2*N))**N<1e-17
    J0=np.zeros(x.m.shape); J1=J0.copy(); D=J0.copy(); a=np.abs(x.m)
    for j in range(N//4+1):      # symmetric: angles t in [0, pi/2]
        t=2*math.pi*j/N; w=(2. if j in (0,N//4) else 4.)/N
        s,c=[float(q) for q in el.sincos(t)]; sy,cy=el.sincos(x.m*s); J0+=w*cy; J1+=w*s*sy; D+=w*c*c*cy     # J1(x)/x = (1/2pi) int cos^2 t cos(x sin t) dt
    e=(4*(a+1)+N/4+20)*2*U+x.r+1e-16; return B(J0,e),B(J1,e),B(D,e)
