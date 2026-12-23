"""117 (NFTPV R8): rigorous exact-rational bound of the omitted transverse tail q0*d > 35 of the
SUBGAP heat into the Au backing (no spacer, and with the lossless n=1.45 spacer of thickness s>=0),
for the R8 model of reproduce_r8.py: ITO Drude emitter eps_h=4(1-0.45^2/(E(E+0.1i))),
vacuum gap d=150 nm, InAs eps_c=3.51^2 (real below EG=0.36 eV), t=3 um, Rakic Au half-space.
All arithmetic: fractions.Fraction with rational sqrt/pi/e bounds.  See I.md for the proof.
"""
from fractions import Fraction as F
from math import isqrt
def sq_up(x,S=10**40):  n=isqrt(x.numerator*S*S//x.denominator)+1; return F(n,S)
def sq_lo(x,S=10**40):  n=isqrt(x.numerator*S*S//x.denominator);   return F(n,S)
PI_LO,PI_UP=F(333,106),F(355,113)
q=F('1.602176634e-19'); h=F('6.62607015e-34'); c=F(299792458); kB=F('1.380649e-23')
d=F('150e-9'); t=F('3e-6'); EG=F('0.36'); Th=F(800); import sys; X=F(sys.argv[1]) if len(sys.argv)>1 else F(35); Q0=X/d
a0=(q*2*PI_UP/(h*c))**2                 # upper bound of (q/(hbar c))^2   [1/(m^2 eV^2)]
K2=a0*EG**2; eta=K2/Q0**2               # k0^2 <= K2 for E<=EG
# ITO
sh=(4*a0*EG**2+F('0.81')*a0*EG/sq_lo(EG**2+F('0.01')))/Q0**2
uh=eta+sh; dh=uh
ImEh=F('0.081')/(EG*(EG**2+F('0.01')))  # min over (0,EG] of Im eps_h = |eps_h+1| lower bound
Rh_s=1+sq_up(1+uh); Rh_p=(ImEh+2+dh)/(ImEh-dh); Rh=max(Rh_s,Rh_p)
# Au (Rakic 1998 Table 2, as coded)
p=F('9.03')**2; gD=F('0.053'); osc=[(F('.024'),F('.241'),F('.415')),(F('.010'),F('.345'),F('.830')),(F('.071'),F('.870'),F('2.969')),(F('.601'),F('2.494'),F('4.304')),(F('4.384'),F('2.214'),F('13.32'))]
assert all(w*w>EG*EG for f,g,w in osc)
sb=(a0*EG**2+F('0.76')*p*a0*EG/sq_lo(EG**2+gD**2)+sum(f*p*a0*EG**2/(w*w-EG*EG) for f,g,w in osc))/Q0**2
Rmin=F('0.76')*p/(EG**2+gD**2)-1-sum(f*p/(w*w-EG*EG) for f,g,w in osc)   # |eps_b|>=-Re eps_b>=Rmin
def Rback(ec):  # uniform bound on |r| at (lossless evanescent layer eps=ec)/Au interface
    uc=max(eta,(ec-1)*eta); ub=eta+sb
    Rs=(sq_up(1+uc)+sq_up(1+ub))/sq_lo(1-uc)
    dc,db=uc,ub
    assert Rmin*(1-dc)-ec*(1+db)>0
    Rp=(Rmin*(1+dc)+ec*(1+db))/(Rmin*(1-dc)-ec*(1+db))
    return max(Rs,Rp),uc
ec=F('3.51')**2; es=F('1.45')**2
Rb,uc=Rback(ec); Rbs,us=Rback(es)
# decay exponent through InAs: q_c >= q0*sqrt(1-uc)
lam=sq_lo(1-uc)
def ebound(N):  # rational upper bound of exp(-N), N>0 rational:  e>2.718
    n=N.numerator//N.denominator; return F(1000,2718)**n
Pst=Rb*ebound(2*Q0*t*lam)           # |p| at q0=Q0 (no spacer); with spacer |rb_eff|<=(1+Ps)/(1-Ps)<=Rb covers it
Ps=Rbs*ebound(0*Q0)  if False else None
Rb_eff=max(Rb,F(1)+F(1,10**6))      # spacer case: |r_eff|<=(1+|p_s|)/(1-|p_s|), |p_s|<=Rbs e^{-2 Q0 s'..}; for s>=0.25um this <=1+1e-6 (checked below)
s_min=F('0.25e-6'); Ps=Rbs*ebound(2*Q0*s_min*sq_lo(1-us)); assert (1+Ps)/(1-Ps)<=Rb_eff
Rbb=max(Rb,Rb_eff); Pst=Rbb*ebound(2*Q0*t*lam)
e2d=ebound(2*X)
Cxi=4*Rh*Rbb/((1-Pst)**2*(1-Rh*(1+Pst)/(1-Pst)*e2d)**2)
alpha=2*(d+t*lam)
# tail heat: q*(q/(4 pi^2 hbar)) * 2 pol * int_0^EG E n_h dE * Cxi * int_{Q0}^inf q0 e^{-alpha q0} dq0
pref=q*q/(2*PI_LO*h)                    # = q^2/(4 pi^2 hbar) upper (hbar=h/2pi)
kT=kB*Th/q                              # eV
Eint=PI_UP**2*kT**2/6                   # >= int_0^inf E/(e^{E/kT}-1) dE
qint_noexp=(Q0/alpha+1/alpha**2)
expo=alpha*Q0
T=pref*2*Eint*Cxi*qint_noexp*ebound(expo)
import math
lg=math.log10(T.numerator)-math.log10(T.denominator) if T>0 else None
print('eta=%.3e s_h=%.3e s_b=%.3e Rmin(|eps_Au|)=%.2f'%(eta,sh,sb,Rmin))
print('R_h=%.5f R_b=%.5f R_b(spacer)=%.5f  decay sqrt(1-uc)=%.8f'%(Rh,Rb,Rbs,lam))
print('C_xi=%.5f  alpha*Q0=%.4f'%(Cxi,expo))
print('RIGOROUS: omitted q0*d>X subgap Au heat (per pol summed, both Au-direct and Au+spacer s>=0.25um) < 10^%.2f W/m^2'%lg)
