# ID 441: certified maximum core field (re-run with outward-rounded decimal interval arithmetic).
# Every + - * / is computed twice, in a context with ROUND_FLOOR and in one with ROUND_CEILING (correctly rounded
# in the requested direction (General Decimal Arithmetic specification). exp, ln and sqrt are rounded half-even
# to within one unit in the last place; their results are widened by the relative amount 1e-48 (ten units in the
# last place). No margin argument is used: every sign decision is taken on certain interval bounds.
import os, decimal
from decimal import Decimal as Dm, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
PREC=50
DN=Context(prec=PREC,rounding=ROUND_FLOOR,Emax=999999,Emin=-999999); UP=Context(prec=PREC,rounding=ROUND_CEILING,Emax=999999,Emin=-999999)
HE=Context(prec=PREC,rounding=ROUND_HALF_EVEN,Emax=999999,Emin=-999999)
decimal.setcontext(HE)
class V:
    __slots__=('lo','hi')
    def __init__(s,lo,hi=None):
        if not isinstance(lo,Dm): lo=Dm(lo)
        if hi is None: hi=lo
        elif not isinstance(hi,Dm): hi=Dm(hi)
        assert lo<=hi, (lo,hi); s.lo=lo; s.hi=hi
    def __add__(s,o): o=cv(o); return V(DN.add(s.lo,o.lo),UP.add(s.hi,o.hi))
    __radd__=__add__
    def __sub__(s,o): o=cv(o); return V(DN.subtract(s.lo,o.hi),UP.subtract(s.hi,o.lo))
    def __rsub__(s,o): return cv(o)-s
    def __neg__(s): return V(-s.hi,-s.lo)
    def __mul__(s,o):
        o=cv(o); a=(s.lo,s.hi); b=(o.lo,o.hi)
        return V(min(DN.multiply(x,y) for x in a for y in b),max(UP.multiply(x,y) for x in a for y in b))
    __rmul__=__mul__
    def __truediv__(s,o):
        o=cv(o); assert o.lo>0 or o.hi<0, 'division by interval containing 0'
        a=(s.lo,s.hi); b=(o.lo,o.hi)
        return V(min(DN.divide(x,y) for x in a for y in b),max(UP.divide(x,y) for x in a for y in b))
    def __rtruediv__(s,o): return cv(o)/s
    def exp(s): return V(wdn(HE.exp(s.lo)).max(Dm(0)),wup(HE.exp(s.hi)))
    def ln(s): assert s.lo>0; return V(wdn(HE.ln(s.lo)),wup(HE.ln(s.hi)))
    def sqrt(s): assert s.lo>=0; return V(wdn(HE.sqrt(s.lo)).max(Dm(0)),wup(HE.sqrt(s.hi)))
    def __repr__(s): return '[%s, %s]'%(s.lo,s.hi)
REL=Dm('1e-48')   # one ulp of a 50-digit result r is at most |r| 1e-49
def wdn(r): return DN.subtract(r,UP.multiply(abs(r),REL))
def wup(r): return UP.add(r,UP.multiply(abs(r),REL))
def cv(x): return x if isinstance(x,V) else V(x)
def vmin(a,b): return V(min(a.lo,b.lo),min(a.hi,b.hi))
def vmax(a,b): return V(max(a.lo,b.lo),max(a.hi,b.hi))
T=V(Dm(os.environ.get("T441","150")))
q=V('1.602176634e-19'); kB=V('1.380649e-23'); e0=V('8.8541878128e-12'); eps=V('11.7')*e0
N=V('1e22'); d=Dm('0.2e-6'); Dtot=Dm('51.84241765564262e-6'); Lc=DN.subtract(Dtot,2*d); assert Lc==UP.subtract(Dtot,2*d)
VT=kB*T/q
Eg=V('1.17')-V('4.73e-4')*T*T/(T+600+36)
r=T/300; r15=r*r.sqrt()
Nc=V('2.8e25')*r15; Nv=V('1.04e25')*r15
ni=(Nc*Nv).sqrt()*(-(Eg/(VT*2))).exp()
aD=(V('0.0455')/VT).exp()*2/Nc; aA=(V('0.04439')/VT).exp()*4/Nv
def root(a):
    """enclosure of the root m of m - ni^2/m - N/(1+a m) (strictly increasing in m): bisection moving an end
    only on a certain sign."""
    lo,hi=Dm(1),Dm(2)*N.hi
    for _ in range(300):
        m=HE.divide(lo+hi,2)
        if m<=lo or m>=hi: break
        M=V(m); g=M-ni*ni/M-N/(1+a*M)
        if g.hi<0: lo=m
        elif g.lo>0: hi=m
        else: break
    M=V(lo); g=M-ni*ni/M-N/(1+a*M); assert g.hi<0
    M=V(hi); g=M-ni*ni/M-N/(1+a*M); assert g.lo>0
    return V(lo,hi)
nR=root(aD); pL=root(aA)
phR=VT*(nR/ni).ln(); phL=-(VT*(pL/ni).ln())
phR_lo=phR.lo; phR_hi=phR.hi; phL_lo=phL.lo; phL_hi=phL.hi
Q=q/eps; K=Q*VT*2
from functools import lru_cache
@lru_cache(maxsize=None)
def _ep(f): return (V(f)/VT).exp()
def _e(f): return (f/VT).exp() if isinstance(f,V) else _ep(f)
def n(f): return ni*_e(f)
def p(f): return ni/_e(f)
def HD(f): nn=n(f); return VT*(nn+p(f))-N*f+N*VT*(1+aD*nn).ln()
def HA(f): pp=p(f); return VT*(n(f)+pp)+N*f+N*VT*(1+aA*pp).ln()
def xmax(x0,x1):  # upper bound of max of x/(1+x)^2 over x in hull(x0,x1) (x0,x1 intervals, positive)
    if x0.lo<=1<=x1.hi or x1.lo<=1<=x0.hi: return V('0.25')
    v0=x0/((1+x0)*(1+x0)); v1=x1/((1+x1)*(1+x1)); return V(max(v0.hi,v1.hi))
def _cell(x0,x1,G0,G1,Gf,sg,depth):
    h=V(x1)-V(x0); f0=1/G0.sqrt(); f1=1/G1.sqrt()
    s=sg(x0,x1,G0,G1)
    if s!=0:
        xmid=V(DN.divide(DN.add(x0,x1),2),UP.divide(UP.add(x0,x1),2))   # encloses the exact midpoint
        fm=1/Gf(xmid).sqrt(); tr=h*(f0+f1)/2; mi=h*fm
        return (mi.lo,tr.hi) if s>0 else (tr.lo,mi.hi)
    if depth>0:
        xm=HE.divide(x0+x1,2); Gm=Gf(xm)
        a=_cell(x0,xm,G0,Gm,Gf,sg,depth-1); b=_cell(xm,x1,Gm,G1,Gf,sg,depth-1)
        return (DN.add(a[0],b[0]),UP.add(a[1],b[1]))
    return ((h*vmin(f0,f1)).lo,(h*vmax(f0,f1)).hi)
def cells_bracket(pts, Gf, sgn_info, depth=10):
    """f=G^{-1/2} is monotone on each cell; convex cells: [midpoint, trapezoid]; concave: [trapezoid, midpoint];
    undecided: bisect, finally the monotone bound. Endpoint sums are accumulated with directed rounding."""
    lo=Dm(0); hi=Dm(0)
    G=[Gf(x) for x in pts]
    for g in G:
        if not g.lo>0: return None
    for i in range(len(pts)-1):
        a,b=_cell(pts[i],pts[i+1],G[i],G[i+1],Gf,sgn_info,depth)
        lo=DN.add(lo,a); hi=UP.add(hi,b)
    return lo,hi
def geom(a,b,u0,r,toward):
    us=[Dm(0)]; u=u0
    L=b-a
    while u<L: us.append(u); u=min(u*r,u+HMAX)
    us.append(L)
    pts=[b-x for x in reversed(us)] if toward=='b' else [a+x for x in us]
    pts[0]=a; pts[-1]=b; assert all(x<y for x,y in zip(pts,pts[1:]))
    return pts
R_=Dm('1.002'); U0=Dm('1e-13'); HMAX=Dm('1e-4')
def tauD(f2,C,phR):
    f2=Dm(f2); C=V(C) if not isinstance(C,V) else C
    A=C+K*(n(f2)+p(f2))-Q*HD(f2)*2
    Gf=lambda x: A+Q*HD(x)*2
    if not Gf(phR).lo>0: return (Dm('Infinity'),Dm('Infinity'))
    pts=geom(f2,phR,U0,R_,'b'); 
    def sg(x0,x1,G0,G1):
        gp=-(Q*(n(x1)-p(x1)-N/(1+aD*n(x1)))*2)         # bound for |G'| from below (G'<0, increasing)
        gpp=Q*((n(x1)+p(x0))/VT+N*xmax(aD*n(x0),aD*n(x1))/VT)*2
        if not gp.lo>=0: return 0
        if (gp*gp*3-G0*gpp*2).lo>0: return 1
        gpM=-(Q*(n(x0)-p(x0)-N/(1+aD*n(x0)))*2)
        gppm=Q*((n(x0)+p(x1))/VT)*2
        if (gpM*gpM*3-G1*gppm*2).hi<0: return -1
        return 0
    return cells_bracket(pts,Gf,sg)
def tauA(f1,C,phL):
    f1=Dm(f1); C=V(C) if not isinstance(C,V) else C
    A=C+K*(n(f1)+p(f1))-Q*HA(f1)*2
    Gf=lambda x: A+Q*HA(x)*2
    if not Gf(phL).lo>0: return (Dm('Infinity'),Dm('Infinity'))
    pts=geom(phL,f1,U0,R_,'a'); 
    def sg(x0,x1,G0,G1):
        gp=Q*(n(x0)-p(x0)+N/(1+aA*p(x0)))*2
        gpp=Q*((n(x1)+p(x0))/VT+N*xmax(aA*p(x1),aA*p(x0))/VT)*2
        if not gp.lo>=0: return 0
        if (gp*gp*3-G1*gpp*2).lo>0: return 1
        gpM=Q*(n(x1)-p(x1)+N/(1+aA*p(x1)))*2
        gppm=Q*((n(x0)+p(x1))/VT)*2
        if (gpM*gpM*3-G0*gppm*2).hi<0: return -1
        return 0
    return cells_bracket(pts,Gf,sg)
def tauC(f1,f2,C,M=6000):
    f1=Dm(f1); f2=Dm(f2); C=V(C) if not isinstance(C,V) else C
    Gf=lambda x: C+K*(n(x)+p(x))
    def sg(x0,x1,G0,G1):
        if x0>=0:
            gp=K*(n(x0)-p(x0))/VT; Gx=G1; gpp=K*(n(x1)+p(x1))/VT/VT
            gpM=K*(n(x1)-p(x1))/VT; Gn=G0; gppm=K*(n(x0)+p(x0))/VT/VT
        else:
            gp=K*(p(x1)-n(x1))/VT; Gx=G0; gpp=K*(n(x0)+p(x0))/VT/VT
            gpM=K*(p(x0)-n(x0))/VT; Gn=G1; gppm=K*(n(x1)+p(x1))/VT/VT
        if gp.lo>=0 and (gp*gp*3-Gx*gpp*2).lo>0: return 1
        if (gpM*gpM*3-Gn*gppm*2).hi<0: return -1
        return 0
    lo=hi=Dm(0)
    for a,b in ((f1,Dm(0)),(Dm(0),f2)):
        pts=sorted(set([HE.add(a,HE.divide(HE.multiply(b-a,i),M)) for i in range(M+1)])); pts[0]=a; pts[-1]=b

        r=cells_bracket(pts,Gf,sg); lo=DN.add(lo,r[0]); hi=UP.add(hi,r[1])
    return lo,hi
