"""Independent recomputation of printed device numbers (standard formulas only). Each line: name, printed, computed, relative difference."""
from math import *
import sys
c=299792458.; hb=1.054571817e-34; h=2*pi*hb; e=1.602176634e-19; me=9.1093837e-31; mu0=1.25663706212e-6; kB=1.380649e-23; G=6.6743e-11
R=[]; bad=0
def ck(n,p,v,tol=.01):
    global bad
    d=abs(v-p)/abs(p) if p else abs(v); ok=d<=tol; bad+=not ok; R.append(f"{'ok ' if ok else 'BAD'} {n:58s} printed {p:<12.6g} computed {v:<12.6g} diff {d:.2%}")
def quad(f,a,b,n=2000):
    s=(b-a)/n; return s/3*(f(a)+f(b)+4*sum(f(a+(2*k+1)*s) for k in range(n//2))+2*sum(f(a+2*k*s) for k in range(1,n//2)))
ET=2*me*c**2; mue=2*pi*me**2*c**3/hb
ck('E_T = 2 m c^2 (J)',1.637e-13,ET); ck('mu_e = 2 pi m^2 c^3/hbar (J/m)',1.33212,mue)
# block magnet J.71
def Bz(z,Br=1.2,A=.02,B=.02,L=.01): f=lambda z:atan(A*B/(2*z*sqrt(4*z*z+A*A+B*B))); return Br/pi*(f(z)-f(z+L))
for z,p in((1e-3,.367),(1e-2,.123),(15e-3,.0666)): ck(f'block field on axis {z*1e3:.0f} mm (T)',p,Bz(z))
# coupling J.73: block of two charged faces, coil radius r, N=300
def Bzp(x,y,z,Br=1.2,A=.01,B=.01,L=.01):
    def g(z): return sum(sx*sy*atan2((x+sx*A)*(y+sy*B),z*sqrt((x+sx*A)**2+(y+sy*B)**2+z*z)) for sx in(1,-1) for sy in(1,-1))
    return Br/4/pi*(g(z)-g(z+L))
def flux(z,r,nr=40,nf=24): return sum(Bzp((i+.5)*r/nr*cos(2*pi*(j+.5)/nf),(i+.5)*r/nr*sin(2*pi*(j+.5)/nf),z)*(i+.5)*(r/nr)**2*2*pi/nf for i in range(nr) for j in range(nf))
def K(z,r=.01,N=300): d=1e-4; return N*(flux(z-d,r)-flux(z+d,r))/2/d
m=1.2/mu0*.02*.02*.01
ck('dipole-dipole coupling at 20 mm (N/A), r=10 mm',1.35,300*pi*.01**2*3*mu0*m/(2*pi*.02**4)); ck('coupling finite block, coil 15 mm (N/A)',.546,K(.015),.03); ck('coupling 8.7 mm (N/A)',1.35,K(.0087),.03); ck('coupling 5 mm (N/A)',2.54,K(.005),.03)
ck('least starting force ka+Fs (N)',1.35,800*1.5e-3+.15); ck('least starting work (J)',1.125e-3,.5*800*1.5e-3**2+.15*1.5e-3)
KE=8.97e-3; ck('force of the turn K E_T/4a (N)',1.495,KE/6e-3); ck('cells per turn',5.48e10,KE/ET); ck('line per turn (m)',6.73e-3,KE/mue)
ck('pole pull 4 cm2 at 1.2 T (N)',229,1.2**2*4e-4/2/mu0); ck('field for 1.495 N at 4 cm2 (T)',.097,sqrt(1.495*2*mu0/4e-4)); ck('yoke thickness (m) for w=20 mm, Bs=1.6',7.5e-3,1.2*4e-4/(2*.02*1.6))
ck('Halbach face field (T)',.93,1.2*sin(pi/8)/(pi/8)*(1-exp(-pi/2)))
Q=300
def M(d,a=.05):
    k2=4*a*a/(4*a*a+d*d); k=sqrt(k2); n=400
    Kk=quad(lambda t:1/sqrt(1-k2*sin(t)**2),0,pi/2,n); Ek=quad(lambda t:sqrt(1-k2*sin(t)**2),0,pi/2,n); return mu0*a*((2/k-k)*Kk-2/k*Ek)
L=mu0*.05*(log(8*.05/.001)-2)
for d,p in((.1,.79),(.5,.003)): U=M(d)/L*Q; ck(f'ring transfer at {d*100:.0f} cm',p,U*U/(1+sqrt(1+U*U))**2,.12)
ck('capacitor (F)',.02,2*.0897/(25-16),.02); w=20*pi; ck('slider acceleration (m/s2)',7.1,1.5e-3*w*w*1.2); ck('slider mass (kg)',.2026,800/w**2)
ck('c1 of (J.104)',.4210,2*sqrt(1-4/pi**2)-2+4/pi*asin(2/pi),.001); ck('rim stress (Pa)',.02e6,7850*w*w*.025**2,.05)
ck('buckling of the rod (N)',3.1e3,pi**2*200e9*pi*.003**4/64/.05**2,.02); ck('wire resistance (Ohm)',1.6128,1.68e-8*18.85/(pi*.25e-3**2),.02); ck('winding temperature (K)',66,.83/(10*12.6e-4))
ck('coil heat per turn (J)',89.61e-3,8.969e-3+.5*1.6128*.1); ck('Gd plate loss (W/m3)',1.8,pi**2*1.2**2*100*1e-8/(6*1.31e-6),.03); ck('tau of pickup (s)',.13e-3,.806e-3/6.13,.02)
ck('Landauer bit at 300 K (J)',2.9e-21,kB*300*log(2),.02)
# J.115
RL,Rc,X=2.,.05,.5; Om=100*pi; i=sqrt(2e5/3/RL); A=i*hypot(RL+Rc,X)/Om; Pc=1.5*Rc*i*i; P=1e5+Pc+1500; T=86400
ck('J.115 current (A)',182.6,i); ck('J.115 emf (V)',385.3,A*Om); ck('J.115 linkage (Wb)',1.226,A); ck('J.115 torque (N m)',331.0,P/Om); ck('J.115 cells per s',6.35e17,P/ET); ck('J.115 cells per day',5.49e22,P*T/ET); ck('J.115 line speed (m/s)',7.81e4,P/mue); ck('J.115 day energy (J)',8.99e9,P*T); ck('J.115 mass (kg)',1.0e-7,P*T/c**2)
# new section
phi0=h/2/e; Lam=P*T/mue
ck('J.121 line of a day (m)',6.75e9,Lam); ck('J.121 energy per volume and field (J/m3 T)',6.44e14,mue/phi0); ck('J.121 container of a day at 1 T (m3)',1.40e-5,Lam*phi0); ck('J.121 spacing at 1 T (m)',4.55e-8,sqrt(phi0)); ck('J.121 container of a year at 1 T (m3)',5.10e-3,Lam*phi0*365.25)
ck('J.121 share of iron rest energy at 1 T',9.1e-7,mue/phi0/(7870*c*c))
b=Om*mu0*5.8e7*.1*1e-3/3; ck('J.119 shell number b',.763,b); ck('J.119 shell |H/H0|',.795,1/hypot(1,b))
z5=sum(1/n**5 for n in range(1,2000)); B=3*z5/(64*pi**6); ck('J.103 radius limit (m), rho=5.245e-10',1.32e-5,(10*hb*c*B/5.245e-10)**.25)
a=1e-13; n=(1e-2/a)**4; H=2.2e-18; eps=2*(1e-2*H/c)**2; ma=me*c/hb*a; Nf=4; k=16; bb=300; ck('J.116 relative size of the correction',2e-8,2*eps*(k/ma+n*(Nf*k/ma+bb)),9)
ck('J.125 2e (C)',3.204e-19,2*e); ck('J.127 2 m c^2 (eV)',1.022e6,2*me*c*c/e,.001); ck('J.127 pickup voltage (V)',.0699,1.1132e-3*20*pi); ck('J.127 pickup share',1.4e-7,2*.0699*e/(2*me*c*c),.03); ck('J.127 winding share',7.5e-4,2*385.3*e/(2*me*c*c)); ck('J.127 spin energy at 1.2 T, pair (eV)',1.4e-4,2*9.2740100783e-24*1.2/e)
hbc=hb*c; ub=lambda B:B*B/2/mu0; st=lambda a,B:sqrt(3*hbc*pi**2/(a*a*4*ub(B)))
ck('J.128 reference magnet, least l* (m)',6.4e-14,st(.01,1.2)); ck('J.128 7 T magnet, greatest l* (m)',3.7e-16,st(.3,7.),.02)
dn=(12+2*17)*1e-23*(1.2/2.5)**2; ck('J.131 birefringence bound at 1.2 T',1.1e-22,dn,.05); ck('J.131 quality factor',1.9e22,2/dn,.02); ck('J.128 field energy density 1.2 T (J/m3)',5.73e5,ub(1.2))
un=3*z5/(64*pi**6); be=24*un*hbc/1e-76; nu=4*ub(1.2)
ck('J.132 n^2 u at 7 T (J/m3)',7.8e7,4*ub(7.)); ck('J.132 lower bound on K (J/m3)',2e28,nu/dn,.1); ck('J.132 decay lengths, birefringence',51,log(1/dn),.02); ck('J.134 K at 1e-19 m (J/m3)',7.7e48,20*be); ck('J.134 drop (J/m3)',2.9e47,9.06e-4*hbc/1e-76,.02); ck('J.134 decay lengths',98,log(20*be/nu),.01); ck('J.134 displacement',5e-22,sqrt(2e6/(20*be)),.05)
for nm,Ms,BA,p1,p2 in(('Nd-Fe-B',1.61,7.6,5e-22,7e-8),('Sm-Co',1.07,40.,2e-21,5e-8),('ferrite',.48,1.7,3e-23,2e-7)):
    MB=Ms/mu0*BA; ck('J.136 needed s/MBA '+nm,p1,MB/2e28,.35); ck('J.136 thermal s/MBA '+nm,p2,(27*kB*300/(8*MB*4e-6))**(1/3),.15)
K3=3/(64*pi**6); S1=lambda t:sum(cos(k*t)/k**5 for k in range(1,60)); P1=lambda t:K3*(S1(0)-S1(t)); Us=lambda x:12*P1(2*pi*x)-8*P1(2*pi*x/3)-4*P1(4*pi*x/3); Ag=2/3/1.2; T1=[Us(k/200) for k in range(201)]
def Ep(r,w=32.): return 4*pi*Ag/w*sum((r+w*(1-k/200))**2 for k in range(201))/201+4*pi*w*sum(T1[k]*(r+w*(1-k/200))**2 for k in range(201))/201+4*pi/3*r**3*T1[200]
def E0(q,w=32.): return 4*pi*(Ag*q*q*w/3+w**3*sum(Us(q*k/60)*(1-k/60)**2 for k in range(61))/61)
top=max(Ep(k/2) for k in range(400)); ck('J.138 passage (hbar c/R)',909.1,top,.01); ck('J.138 below 910',1,float(top<910)); ck('J.138 first part below 120',1,float(max(E0(k/10) for k in range(11))<120)); ck('J.138 energy at 1e-19 m (J)',2.9e-4,910*hbc/1e-19); ck('J.138 fall at large r',1,float(Ep(400.)<0)); ck('J.137 m in units',17.92,121/144*64/3)
ck('J.142 winding (J/A)',2.23e-3,2*1.1132e-3); ck('J.142 Nd-Fe-B (J/m3)',9.74e6,1.61/mu0*7.6)
R.append(f'J.116 value {2*eps*(k/ma+n*(Nf*k/ma+bb)):.3g} eps {eps:.3g} m0 a {ma:.3g}')
R.append(f'quartic b0 log form at pc/mc2=1e3: {(log(2e3)-1)/(8*pi**2):.4g} x 1/(hbar c)^3')
print('\n'.join(R)); print('checked',len(R)-2,'bad',bad)
