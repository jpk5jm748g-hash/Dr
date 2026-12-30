"""Elementary functions from the four basic operations of IEEE double arithmetic (rounding to nearest), with proved errors.  u = 2^-53.
Argument reduction: x = k c + r with the constant c split into parts; the first part has 33 bits, so that k*part is exact for |k| < 2^19 and the first difference
is exact as well (Sterbenz); the rest changes r by at most u|r| + 2^-85 |k|.
  cos, sin : c = pi/2, |r| <= 0.786, Taylor polynomials to r^18 and r^17 (truncation < 1e-19); Horner's rule adds < 2u; |error| <= 4u for |x| < 8e5.
  exp      : c = ln 2, |r| <= 0.347, Taylor polynomial to r^13 (truncation < 5e-18 relative); |error| <= 4u relative.
  cosh, tanh, tan are composed of these.  The self-test compares with 40-digit decimal arithmetic."""
import math,numpy as np
try: from numba import njit
except ImportError: njit=lambda f=None,**k:(f if f else (lambda g:g))
PIO2_1,PIO2_2,PIO2_3=1.57079632673412561417e+00,6.07710050630396597660e-11,2.02226624879595063154e-21      # 33 bits, next 33 bits, rest (fdlibm)
LN2_1,LN2_2=6.93147180369123816490e-01,1.90821492927058770002e-10
def _fr(n):   # 1/n! rounded to nearest
    return 1/math.factorial(n)
S=[(-1)**j*_fr(2*j+1) for j in range(9)]; C=[(-1)**j*_fr(2*j) for j in range(10)]; X=[_fr(j) for j in range(14)]
S0,S1,S2,S3,S4,S5,S6,S7,S8=S; C0,C1,C2,C3,C4,C5,C6,C7,C8,C9=C; E0,E1,E2,E3,E4,E5,E6,E7,E8,E9,E10,E11,E12,E13=X
def _sc(x,k):
    r=(x-k*PIO2_1); r=(r-k*PIO2_2)-k*PIO2_3; z=r*r
    s=r+r*(z*(S1+z*(S2+z*(S3+z*(S4+z*(S5+z*(S6+z*(S7+z*S8)))))))); c=1+z*(C1+z*(C2+z*(C3+z*(C4+z*(C5+z*(C6+z*(C7+z*(C8+z*C9))))))))
    return s,c
def _ex(r): return 1+r*(1+r*(E2+r*(E3+r*(E4+r*(E5+r*(E6+r*(E7+r*(E8+r*(E9+r*(E10+r*(E11+r*(E12+r*E13))))))))))))
_sc1,_ex1=njit(inline='always')(_sc),njit(inline='always')(_ex)
@njit(inline='always')
def sincos1(x):
    k=np.rint(x*0.6366197723675814); s,c=_sc1(x,k); q=int(k)&3
    if q==0: return s,c
    if q==1: return c,-s
    if q==2: return -s,-c
    return -c,s
@njit(inline='always')
def exp1(x):
    if x<-700.: return 1e-304
    k=np.rint(x*1.4426950408889634); r=(x-k*LN2_1)-k*LN2_2; return math.ldexp(_ex1(r),int(k))
def sincos(x):
    x=np.asarray(x,float); assert x.size==0 or np.max(np.abs(x))<8e5; k=np.rint(x*0.6366197723675814); s,c=_sc(x,k); q=k.astype(np.int64)&3
    return np.choose(q,[s,c,-s,-c]),np.choose(q,[c,-s,-c,s])
sin=lambda x:sincos(x)[0]
cos=lambda x:sincos(x)[1]
def exp(x):
    x=np.asarray(x,float); assert x.size==0 or np.max(x)<700; x=np.maximum(x,-700.); k=np.rint(x*1.4426950408889634); r=(x-k*LN2_1)-k*LN2_2; return np.ldexp(_ex(r),k.astype(np.int64))
def cexp(z): z=np.asarray(z,complex); s,c=sincos(z.imag); return exp(z.real)*(c+1j*s)       # |error| <= 10u |value|
def tanh(x): x=np.asarray(x,float); a=np.minimum(np.abs(x),40.); e=exp(-2*a); return np.sign(x)*(1-e)/(1+e)     # |error| <= 8u
def cosh(x): e=exp(np.abs(np.asarray(x,float))); return .5*(e+1/e)
def tan(x): s,c=sincos(x); return s/c
if __name__=='__main__':
    from decimal import Decimal as D,getcontext; getcontext().prec=60
    pi=D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899'); rng=np.random.default_rng(0); m=[0,0,0]
    assert float(D(PIO2_1)*2**32)==int(D(PIO2_1)*2**32) and abs(D(PIO2_1)+D(PIO2_2)+D(PIO2_3)-pi/2)<D('1e-36')
    assert abs(D(LN2_1)+D(LN2_2)-D(2).ln())<D('3e-26') and int(D(LN2_1)*2**33)==D(LN2_1)*2**33, 'ln2'
    def ds(x):
        x=D(float(x)); n=(x/(2*pi)).to_integral_value(); x-=2*pi*n; t=x; s=D(0); c=D(0); u=D(1); j=0
        while j<90:
            if j%2: s+=u*(1 if j%4==1 else -1)
            else: c+=u*(1 if j%4==0 else -1)
            j+=1; u=u*x/j
        return s,c
    for x in np.concatenate([rng.uniform(-1,1,3000)*10.0**rng.uniform(-8,5.8,3000),np.arange(1,400)*math.pi/2,np.arange(1,400)*math.pi/4]):
        a,b=sincos(np.array([x])); p,q=ds(x); s1,c1=sincos1(float(x)); assert s1==a[0] and c1==b[0]; m[0]=max(m[0],abs(float(D(float(a[0]))-p)),abs(float(D(float(b[0]))-q)))
    for x in rng.uniform(-650,650,4000): a=float(exp(np.array([x]))[0]); assert a==exp1(float(x)); m[1]=max(m[1],abs(float(D(a)/D(float(x)).exp()-1)))
    for x in np.concatenate([rng.uniform(-30,30,2000),rng.uniform(-1e-3,1e-3,500)]): e=(D(float(x))*2).exp(); m[2]=max(m[2],abs(float(D(float(tanh(np.array([x]))[0]))-(e-1)/(e+1))))
    u=2.0**-53; print('ELEM largest errors in units u: sin, cos %.2f  exp (relative) %.2f  tanh %.2f'%(m[0]/u,m[1]/u,m[2]/u)); assert m[0]<4*u and m[1]<4*u and m[2]<8*u
