from mpmath import *
mp.dps=30
c=mpf(299792458);e0=mpf('8.8541878128e-12');me=mpf('9.1093837015e-31');e=mpf('1.602176634e-19')
R={}
def ok(n,a,b,rel=1e-6): print(('ok ' if abs(a-b)<=rel*abs(b) else 'XX '),n,nstr(a,12),nstr(mpf(b),12))
k=2*pi*30e9/c; a=mpf('.025');L=mpf('.01');be=mpf('.5');d=mpf('.03')
nc=e0*me*(2*pi*30e9)**2/e**2; ko=2*pi/780e-9; nco=e0*me*(2*pi*c/780e-9)**2/e**2
ok('nc',nc,1.11639835e19); 
n=sqrt(mpf('.1')); T=1/(1+(1-n**2)**2/(4*n**2)*sin(n*k*L)**2); ok('15.4.1 T',T,.37146107005)
ph=ko*L*(1-sqrt(1-nc/nco)); ok('phimax',ph,2.4538363e-4); ok('f 1mm',ko*1e-6/(2*ph),1.6414e4,1e-4); ok('f .5mm',ko*mpf('.0005')**2/(2*ph),4.10345e3)
p9=ko*L*(1-sqrt(1-.9*nc/nco)); t=(5/(100*p9*sqrt(1.2e6)))**(mpf(2)/100); ok('14.4.3 t',t,.968960); ok('snr .99',100*p9*sqrt(mpf(1.2e6)*mpf('.99')**100),14.64,1e-3); ok('snr .9',100*p9*sqrt(mpf(1.2e6)*mpf('.9')**100),.125,5e-3)
C=pi*a**2*L*be/(2*d); ok('C',C,1.636246173744684e-4,1e-12); ok('Kinf',k**2*C/4/pi,5.1475386984839595,1e-12)
x=k*a; b=lambda n,x:(x/2)**n/factorial(n)*exp(x**2/(4*(n+1))); D=lambda M,x:4*(b(M,x)/(1-x/(2*(M+1)))+b(M+2,x)/(1-x/(2*(M+3)))); ok('20.5.1',D(45,x),3.1106744283e-15); ok('d45 .3',D(45,.3*x),2.31057212e-39)
ok('Einf tail',k**2/4/pi*C*D(45,x),1.60123170e-14); ok('Pscat tail',2*pi*30e9*e0/8*C*D(45,x)**2,3.30306886e-34)
F=-k**2*be*a**2*L/(8*(1+d*j)); ok('Born re',F.real,-.15428730238237465,1e-12); ok('Born im',F.imag,.00462861907147124,1e-12)
kp=mpf('.3')*k; ok('J1^2',besselj(1,kp*a)**2,.0797094199905545,1e-10); ok('24.2',sqrt(1-besselj(1,kp*a)**2),.959317768004661,1e-10)
ok('Pabs',2*pi*30e9*e0/2*C,1.36542704696e-4)
ok('27.2.3',quad(lambda x:quad(lambda y:4*log((sqrt(x*x+y*y+.25)+.5)/sqrt(x*x+y*y))*2,[0,.5]),[0,.5]),6*log((1+sqrt(3))/sqrt(2))-pi/2,1e-4)
S=lambda u:sin(u)/u; h=mpf('.0025'); tt=[mpf('.3'),sqrt(mpf('.91'))]; ok('Fh 2.5',S(k*tt[0]*h/2)*S(k*tt[1]*h/2),.9005146871,1e-9); B=abs(F); ok('h bound',sqrt(24*mpf('1e-3')/B)/k,.6271370e-3)
def Rz(Q): return 8*(besselj(1,Q)/Q-2*besselj(2,Q)/Q**2)/1
def far(th):
    s=[sin(th),cos(th)]; q=abs(kp-k*s[0])*a; w=(k*tt[1]-k*s[1])*L/2; r=(4*(besselj(1,q)/q-2*besselj(2,q)/q**2)) if q else 1; return F*r*(S(w) if w else 1)
for th,v in((0,.044851130783),(25,-.073808937920),(45,.007667285495),(60,-.011001710117),(90,.000538174788)): ok('29.1 %d'%th,far(mpf(th)*pi/180).real,v,1e-8)
V=pi*a**2*L; Rr=(3*a**2*L/4)**(mpf(1)/3); v1=1+mpf(3)/4*k**2*Rr**2+k**3*a**2*L/12; print('V40',nstr(v1,8),'<213.85')
v2=1+mpf(3)/4*k**2*Rr**2; w=be/d; s=sqrt(1+d**-2); print('V43',nstr(v2,8),'B',nstr(s+w*v2,8))
l=L/2; J=l*sqrt(a*a+l*l)+a*a*asinh(l/a)-l*l; v3=1+13*k**2*J/24; print('V44',nstr(v3,8),'B',nstr(s+w*v3,8))
q=mpf(.75)**(mpf(5)/3); g=mpf(51)/50*k**2*(J/8+3*Rr**2*q/10)*w; print('B45',nstr(s+w+g,9),'<590.054')
import math
for M,n,tol in((3600,21971,1e-5),(1435,8758,1e-5),(860,5249,1e-5),(591,3607,1e-5)):
    f=lambda n:2*(mpf(M-1)/(M+1))**n; print('deg',M,n,f(n)<tol,f(n-1)<tol)
Ff=lambda t:abs(exp(j*t)*(t*t+j*t-1)+1)/t**2; print('kernel max on [1,8]',nstr(max(Ff(mpf(i)/200) for i in range(1,4000)),8),'<=1.02')
bb=mpf(1887)/800; tn=lambda n:bb**(2*n)/factorial(n)**2
Th=lambda M:sqrt(2*tn(M)/(M+2)+2*tn(M+1)/(M+3)+4*tn(M+2)/((M+4)*(1-bb**2/(M+3)**2))); print('Th13',nstr(Th(13),6),'<4.160e-6','Th15',nstr(Th(15),6),'<1.032e-7')
print('Th16',nstr(sqrt(18*bb**32/(factorial(16)**2*(1-(bb/17)**2))),6),'<1.88e-7')
I=lambda n:quad(lambda x:4*x**3*besselj(n,2*(kp*a/2)*x)**2,[0,1])   # x=r/a ; weight w r dr ~ x^3 dx
I_=[I(n) for n in range(12,24)]; t25=I_[0]+I_[1]+2*sum(I_[2:]); t27=I_[1]+I_[2]+2*sum(I_[3:]); t26=(t25+t27)/2; print('tau25',nstr(sqrt(t25),7),'>1.3944e-5; tau26',nstr(sqrt(t26),7),'<1.157e-5; tau27',nstr(sqrt(t27),7),'<3e-6; L12',nstr(sqrt(I_[0]),7))
print('74 theta',nstr(sqrt(I_[0]/2+I_[1]+mpf(3)/2*I_[2]+2*sum(I_[3:])),8),'<1.1360750e-5')
# Section 104.7
hbar=mpf('1.054571817e-34');G=mpf('6.6743e-11');kB=mpf('1.380649e-23'); m=mpf('1.928');dd=mpf('.376');K=2*G*m*m/dd**3
ok('LPF factor',sqrt(m*m*mpf('1.74e-15')**2/2/(2*hbar*K)),1.69e6,1e-2); Km=pi/3*G*19300; ok('K/m gold',Km,1.35e-6,1e-2); ok('gamma T',hbar*Km/2/kB,5.15e-18,1e-2); ok('1 mg',sqrt(2*hbar*Km/mpf('1e-6')),1.69e-17,1e-2)
sG=2*pi*100; ok('strain floor',sqrt(16*hbar*G*sG/5/c**5),2.4174e-42,1e-3)
# threshold matrix: classical feedback reaches S1 S2 = (hbar K)^2
S1=mpf(3);S2=mpf(1)/3;F1,F2=S1/2,S2/2; ok('feedback S1',F1+1/(4*F2),S1); ok('feedback S2',F2+1/(4*F1),S2)
# retarded static kernel: G_mu * J = J/mu^2 + G_mu*(Laplace J)/mu^2 for a Gaussian, at r=0
mu=mpf(7); Ja=lambda r:exp(-r*r/2); lap=lambda r:(r*r-3)*exp(-r*r/2); I0=quad(lambda r:r*exp(-mu*r)*Ja(r),[0,1,8]); I1=quad(lambda r:r*exp(-mu*r)*lap(r),[0,1,8]); ok('104.11(b)',I0,1/mu**2+I1/mu**2,1e-15)
MZ,MH,v,GF=mpf('91.188'),mpf('125.2'),mpf('246.22'),mpf('1.16638e-5'); s0=mpf(240)**2; la=(1-(MH**2+MZ**2)/s0)**2-4*MH**2*MZ**2/s0**2; ve=-1+4*mpf('.2312'); ok('ZH fb',GF**2*MZ**4/(96*pi*s0)*(1+ve**2)*sqrt(la)*(la+12*MZ**2/s0)/(1-MZ**2/s0)**2*mpf('3.8938e11'),238,1e-2)
ok('h in nucleus GeV',mpf('.308')*mpf('.9389')*mpf('.16')*mpf('.19732698')**3/v/MH**2,9.2e-11,1e-2)
