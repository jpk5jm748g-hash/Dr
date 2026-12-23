# 156: two-sided exact-rational enclosure of the static singular-cell (1/d) integral on the circular torus.
# I(phi) = (1/4pi) int_{|u|<=ht,|v|<=hp} a rho(phi+v) / d(u,v) du dv,  d^2 = 4 rho rho' sin^2(u/2) + 4a^2 sin^2(v/2)
from fractions import Fraction as F
from math import isqrt
class I:  # positive intervals with rational endpoints
    def __init__(s,lo,hi=None): s.lo=F(lo); s.hi=F(hi if hi is not None else lo); assert 0<=s.lo<=s.hi
    def __add__(s,o): o=o if isinstance(o,I) else I(o); return I(s.lo+o.lo,s.hi+o.hi)
    def __mul__(s,o): o=o if isinstance(o,I) else I(o); return I(s.lo*o.lo,s.hi*o.hi)
    def __truediv__(s,o): o=o if isinstance(o,I) else I(o); return I(s.lo/o.hi,s.hi/o.lo)
    def __repr__(s): return '[%.12g, %.12g]'%(float(s.lo),float(s.hi))
SC=10**30
def sqrt_lo(x): return F(isqrt(int(x*SC*SC)),SC)
def sqrt_hi(x): r=sqrt_lo(x); return r if r*r>=x else r+F(1,SC)
def isqrt_I(x): return I(sqrt_lo(x.lo),sqrt_hi(x.hi))
def _atanh2(y):
    z=(y-1)/(y+1); s=F(0); t=z; n=60
    for k in range(n): s+=t/(2*k+1); t*=z*z
    tail=t/((2*n+1)*(1-z*z))
    return 2*s, 2*(s+tail)
LN2=_atanh2(F(2))
def ln_bounds(y):  # y>=1: ln y = k ln2 + ln(y/2^k), y/2^k in [1,2)
    k=0
    while y>=2: y/=2; k+=1
    lo,hi=_atanh2(y)
    return lo+k*LN2[0], hi+k*LN2[1]
def _unused(y):
    z=(y-1)/(y+1); s=F(0); t=z; n=60
    for k in range(n): s+=t/(2*k+1); t*=z*z
    tail=t/((2*n+1)*(1-z*z))
    return 2*s, 2*(s+tail)
def ln_I(x):
    lo,_=ln_bounds(x.lo); _,hi=ln_bounds(x.hi); return I(lo,hi)
def arsinh_I(x):  # x>0
    return ln_I(x+isqrt_I(x*x+1))
def J(al,be,H,Kk):  # int_{-H}^{H} int_{-K}^{K} du dv / sqrt(al^2 u^2 + be^2 v^2), decreasing in al, be
    A=al*H; B=be*Kk
    return I(4)*(A*arsinh_I(B/A) + B*arsinh_I(A/B))/(al*be)
PI=I(F(314159265358979,10**14),F(314159265358980,10**14))
R=F(27,1000); a=F(1,1000)
def cos_I(phi):   # phi in [0,pi], rational point, Taylor with remainder
    s=F(1);t=F(1)
    for n in range(1,30): t*=-phi*phi/((2*n-1)*(2*n)); s+=t
    rem=abs(t*phi*phi/((2*30-1)*(2*30)))
    return s-rem, s+rem
def enclose(phi, N, m=0, q=0):
    h=PI/I(N)          # ht = hp = pi/N
    cl,ch=cos_I(phi)
    rho=I(R+a*cl, R+a*ch)
    rmin=I(rho.lo-a*h.hi, rho.lo-a*h.hi); rmax=I(rho.hi+a*h.hi)
    # sinc lower bound on |t|<=h:  2 sin(t/2)/t >= 1 - h^2/24
    s=I(1-h.hi*h.hi/24)
    al_hi=isqrt_I(rho*rmax); al_lo=isqrt_I(rho*rmin)
    lo=(I(a)*rmin*J(I(al_hi.hi),I(a),h,h))/(I(4)*PI)          # J decreasing in alpha: use alpha upper
    hi=(I(a)*rmax*J(I(al_lo.lo),I(a),h,h))/(I(4)*PI*s)
    Ilo,Ihi=lo.lo,hi.hi
    # Fourier-mode remainder:  S0h e_mq = e_mq (I + r),  |r| <= a rmax/(4 pi s) * 4 h^2 (|m|/alpha_lo + |q|/a)
    rb=(I(a)*rmax*I(4)*h*h*(I(abs(m))/I(al_lo.lo)+I(F(abs(q))/a)))/(I(4)*PI*s) if (m or q) else I(0)
    return Ilo,Ihi,rb.hi

def bounds_rho(rlo,rhi,N,m=0,q=0):
    """Enclosure of I(phi) valid for every phi with rho(phi) in [rlo,rhi]; plus second-order mode remainder bound."""
    h=PI/I(N); hh=h.hi
    s=I(1-hh*hh/24)
    rmin=rlo-a*hh; rmax=rhi+a*hh
    al_hi=isqrt_I(I(rhi*rmax)).hi; al_lo=isqrt_I(I(rlo*rmin)).lo
    lo=(I(a)*I(rmin)*J(I(al_hi),I(a),h,h))/(I(4)*PI)
    Jlo=J(I(al_lo),I(a),h,h)
    hi=(I(a)*I(rmax)*Jlo)/(I(4)*PI*s)
    # second-order remainder:  |r| <= |q| a^2 c1 h^2 J(al_lo)/(4 pi) + (|m|+|q|)^2 h^2 Ihi/2
    rmin_c=rmin   # lower bound for rho(phi') on the cell (rho(phi+v)>=rho-a h)
    c1=(1/s.lo)*(1+rmax/(2*s.lo*s.lo*rmin_c))
    t1=(I(abs(q))*I(a*a*c1)*h*h*Jlo)/(I(4)*PI)
    t2=I(F((abs(m)+abs(q))**2,2))*h*h*I(hi.hi)
    old=(I(a)*I(rmax)*I(4)*h*h*(I(abs(m))/I(al_lo)+I(F(abs(q))/a)))/(I(4)*PI*s)
    return lo.lo,hi.hi,(t1+t2).hi,old.hi
def cosrange(t0,t1):
    """[min,max] of cos on the real interval [t0,t1] given as rational enclosures t0=(lo,hi), t1=(lo,hi), within [0,2pi]."""
    c0=cos_I(t0[0]) if t0[0]<=F(314159265358979,10**14) else None
    def cenc(t):  # enclosure of cos(theta) for theta in [t.lo,t.hi], 0<=theta<=2pi+, Lipschitz
        mid=(t[0]+t[1])/2; w=(t[1]-t[0])/2
        # reduce to [0,pi] by cos(theta)=cos(2pi-theta) using pi interval
        if mid<=PI.lo: x=mid; ex=F(0)
        else: x=2*PI.hi-mid; ex=2*(PI.hi-PI.lo)
        if x<0: x=-x
        lo,hi=cos_I(x); return lo-w-ex, hi+w+ex
    a0,b0=cenc(t0); a1,b1=cenc(t1)
    lo=min(a0,a1); hi=max(b0,b1)
    # interior extremum: cos has minimum -1 at pi
    if t0[0]<=PI.hi and t1[1]>=PI.lo: lo=F(-1)
    if t0[0]<=0: hi=F(1)
    return max(lo,F(-1)),min(hi,F(1))
def galerkin_diag(N,m,q,n=64):
    """Enclosure of  int_0^{2pi} a rho(phi) [I(phi)+r(phi)] dphi  (times 2pi gives the Galerkin diagonal entry for e_{mq})."""
    Slo=F(0); Shi=F(0); rmaxall=F(0)
    for j in range(n):
        t0=(2*PI.lo*j/n,2*PI.hi*j/n); t1=(2*PI.lo*(j+1)/n,2*PI.hi*(j+1)/n)
        cl,ch=cosrange(t0,t1)
        rlo=R+a*cl; rhi=R+a*ch
        lo,hi,rb,_=bounds_rho(rlo,rhi,N,m,q)
        ln_lo=2*PI.lo/n; ln_hi=2*PI.hi/n
        Slo+=ln_lo*a*rlo*lo; Shi+=ln_hi*a*rhi*hi; rmaxall=max(rmaxall,rb)
    # remainder: |int a rho r| <= rmax * int a rho = rmax * 2 pi a R
    E=rmaxall*2*PI.hi*a*R
    return Slo-E,Shi+E,rmaxall
if __name__=='__main__':
    import sys
    N=4096; n=int(sys.argv[1])
    for (m,q) in [(1,1),(8,8),(48,48)]:
        _,_,rb,old=bounds_rho(R-a,R+a,N,m,q)
        print(f'N={N} all phi, (m,q)=({m},{q}): |r|<= {float(rb):.4e} (first-order bound {float(old):.4e})',flush=True)
    Slo=F(0); Shi=F(0)
    for j in range(n):
        t0=(2*PI.lo*j/n,2*PI.hi*j/n); t1=(2*PI.lo*(j+1)/n,2*PI.hi*(j+1)/n)
        cl,ch=cosrange(t0,t1); rlo=R+a*cl; rhi=R+a*ch
        lo,hi,_,_=bounds_rho(rlo,rhi,N,0,0)
        Slo+=2*PI.lo/n*a*rlo*lo; Shi+=2*PI.hi/n*a*rhi*hi
    print(f'n={n}: int_0^2pi a rho(phi) I(phi) dphi in [{float(Slo):.10e},{float(Shi):.10e}] m^3, rel width {float((Shi-Slo)/Slo):.3e}')
    print(f'   Galerkin diagonal entry (0,0) = 2pi * that in [{float(2*PI.lo*Slo):.10e},{float(2*PI.hi*Shi):.10e}] m^3')
    print(f'   mode correction for (m,q): |delta| <= 2pi * 2pi a R * |r|max ; 2pi*2pi*a*R = {float(4*PI.hi*PI.hi*a*R):.6e} m^2')
