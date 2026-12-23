# ID 441: certified maximum core field of the R20/R23 one-dimensional incomplete-ionisation
# p-i-n equilibrium at 150 K and the R22 total thickness, via exact first integrals (time maps)
# and a rigorous cellwise quadrature bracket (convex/concave midpoint-trapezoid, monotone fallback).
# Arithmetic: Python Decimal, 50 digits; + - * / sqrt exp ln are correctly rounded.  All decisions
# are taken with relative margins >= 1e-25, far above the accumulated rounding (< 1e-40 relative).
import sys, time
from decimal import Decimal as Dm, getcontext
getcontext().prec=50
import os; T=Dm(os.environ.get("T441","150"))
q=Dm('1.602176634e-19'); kB=Dm('1.380649e-23'); e0=Dm('8.8541878128e-12'); eps=Dm('11.7')*e0
N=Dm('1e22'); d=Dm('0.2e-6'); Dtot=Dm('51.84241765564262e-6'); Lc=Dtot-2*d
VT=kB*T/q
Eg=Dm('1.17')-Dm('4.73e-4')*T*T/(T+636)
Nc=Dm('2.8e25')*(T/300)**Dm('1.5'); Nv=Dm('1.04e25')*(T/300)**Dm('1.5')
ni=(Nc*Nv).sqrt()*(-(Eg/(2*VT))).exp()
aD=2*(Dm('0.0455')/VT).exp()/Nc; aA=4*(Dm('0.04439')/VT).exp()/Nv
def root(a):
    lo,hi=Dm(1),2*N
    for _ in range(300):
        m=(lo+hi)/2
        if m-ni*ni/m-N/(1+a*m)<0: lo=m
        else: hi=m
    return lo,hi
nR=root(aD); pL=root(aA)
# terminal potentials: phiR=VT ln(nR/ni) enclosed, phiL=-VT ln(pL/ni)
phR_lo=VT*(nR[0]/ni).ln(); phR_hi=VT*(nR[1]/ni).ln()
phL_lo=-VT*(pL[1]/ni).ln(); phL_hi=-VT*(pL[0]/ni).ln()
Q=q/eps; K=2*Q*VT
ONE=Dm(1); TINY=Dm('1e-25')
from functools import lru_cache
@lru_cache(maxsize=None)
def _e(f): return (f/VT).exp()
def n(f): return ni*_e(f)
def p(f): return ni/_e(f)
def HD(f): nn=n(f); return VT*(nn+p(f))-N*f+N*VT*(1+aD*nn).ln()
def HA(f): pp=p(f); return VT*(n(f)+pp)+N*f+N*VT*(1+aA*pp).ln()
def xmax(x0,x1):  # max of x/(1+x)^2 on [x0,x1]
    v=max(x0/(1+x0)**2, x1/(1+x1)**2)
    return Dm('0.25') if x0<=1<=x1 else v
def _cell(x0,x1,G0,G1,Gf,sg,depth):
    h=x1-x0; f0=1/G0.sqrt(); f1=1/G1.sqrt()
    s=sg(x0,x1,G0,G1)
    if s!=0:
        fm=1/Gf((x0+x1)/2).sqrt(); tr=h*(f0+f1)/2; mi=h*fm
        return (mi,tr) if s>0 else (tr,mi)
    if depth>0:
        xm=(x0+x1)/2; Gm=Gf(xm)
        a=_cell(x0,xm,G0,Gm,Gf,sg,depth-1); b=_cell(xm,x1,Gm,G1,Gf,sg,depth-1)
        return (a[0]+b[0],a[1]+b[1])
    return (h*min(f0,f1),h*max(f0,f1))
def cells_bracket(pts, Gf, sgn_info, depth=10):
    """integrand f=G^{-1/2}, monotone on each cell; convex cells: [midpoint,trapezoid];
    concave: [trapezoid,midpoint]; undecided: bisect, finally monotone bound."""
    lo=Dm(0); hi=Dm(0)
    G=[Gf(x) for x in pts]
    for g in G:
        if g<=0: return None
    for i in range(len(pts)-1):
        a,b=_cell(pts[i],pts[i+1],G[i],G[i+1],Gf,sgn_info,depth)
        lo+=a; hi+=b
    return lo*(1-TINY), hi*(1+TINY)
def geom(a,b,u0,r,toward):   # points in [a,b], geometric toward 'b' (or 'a') starting with gap u0
    us=[Dm(0)]; u=u0
    L=b-a
    while u<L: us.append(u); u=min(u*r,u+HMAX)
    us.append(L)
    if toward=='b': return [b-x for x in reversed(us)]
    return [a+x for x in us]
R_=Dm('1.002'); U0=Dm('1e-13'); HMAX=Dm('1e-4')
def tauD(f2,C,phR):
    """time from phi2 to phiR in the donor layer (lower,upper); phR a point value. None-> never reaches."""
    A=C+K*(n(f2)+p(f2))-2*Q*HD(f2)
    Gf=lambda x: A+2*Q*HD(x)
    GR=Gf(phR)
    if GR<=0: return (Dm('Infinity'),Dm('Infinity'))
    pts=geom(f2,phR,U0,R_,'b')
    def sg(x0,x1,G0,G1):
        gp=-2*Q*(n(x1)-p(x1)-N/(1+aD*n(x1)))         # min |G'| on cell (G'<0, increasing)
        gpp=2*Q*((n(x1)+p(x0))/VT+N*xmax(aD*n(x0),aD*n(x1))/VT)
        if gp<0: return 0
        if 3*gp*gp>2*G0*gpp*(1+TINY): return 1
        # concavity test: 3 max|G'|^2 - 2 Gmin Gpp_min <0
        gpM=-2*Q*(n(x0)-p(x0)-N/(1+aD*n(x0)))
        gppm=2*Q*((n(x0)+p(x1))/VT)
        if 3*gpM*gpM*(1+TINY)<2*G1*gppm: return -1
        return 0
    return cells_bracket(pts,Gf,sg)
def tauA(f1,C,phL):
    A=C+K*(n(f1)+p(f1))-2*Q*HA(f1)
    Gf=lambda x: A+2*Q*HA(x)
    if Gf(phL)<=0: return (Dm('Infinity'),Dm('Infinity'))
    pts=geom(phL,f1,U0,R_,'a')
    def sg(x0,x1,G0,G1):
        gp=2*Q*(n(x0)-p(x0)+N/(1+aA*p(x0)))          # min G' (>=0, increasing)
        gpp=2*Q*((n(x1)+p(x0))/VT+N*xmax(aA*p(x1),aA*p(x0))/VT)
        if gp<0: return 0
        if 3*gp*gp>2*G1*gpp*(1+TINY): return 1
        gpM=2*Q*(n(x1)-p(x1)+N/(1+aA*p(x1)))
        gppm=2*Q*((n(x0)+p(x1))/VT)
        if 3*gpM*gpM*(1+TINY)<2*G0*gppm: return -1
        return 0
    return cells_bracket(pts,Gf,sg)
def tauC(f1,f2,C,M=6000):
    Gf=lambda x: C+K*(n(x)+p(x))
    def sg(x0,x1,G0,G1):
        if x0>=0:
            gp=K*(n(x0)-p(x0))/VT; Gx=G1; gpp=K*(n(x1)+p(x1))/VT/VT
            gpM=K*(n(x1)-p(x1))/VT; Gn=G0; gppm=K*(n(x0)+p(x0))/VT/VT
        else:
            gp=K*(p(x1)-n(x1))/VT; Gx=G0; gpp=K*(n(x0)+p(x0))/VT/VT
            gpM=K*(p(x0)-n(x0))/VT; Gn=G1; gppm=K*(n(x1)+p(x1))/VT/VT
        if gp>=0 and 3*gp*gp>2*Gx*gpp*(1+TINY): return 1
        if 3*gpM*gpM*(1+TINY)<2*Gn*gppm: return -1
        return 0
    lo=hi=Dm(0)
    for a,b in ((f1,Dm(0)),(Dm(0),f2)):
        # mesh: geometric toward the outer edge where f varies fastest, plus uniform
        pts=sorted(set([a+(b-a)*i/M for i in range(M+1)]))
        r=cells_bracket(pts,Gf,sg); lo+=r[0]; hi+=r[1]
    return lo,hi
if __name__=='__main__':
    print("T=",T,"VT=",VT,"ni=%.8e"%ni)
    print("phiR in [%.15f,%.15f], phiL in [%.15f,%.15f]"%(phR_lo,phR_hi,phL_lo,phL_hi))
