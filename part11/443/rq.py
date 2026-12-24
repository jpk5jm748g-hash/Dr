from ivlib import I,Fr,PI,expneg
# enclosures
mu0=I(Fr('1.25663706e-6'),Fr('1.25663707e-6'))   # covers 4pi e-7 and CODATA 2018
c=I(299792458)
eps0=1/(mu0*c*c)
w=2*PI*100000
k0sq=w*w*mu0*eps0
def absc(re,im): return (re*re+im*im).sqrt()
rho1=absc(I(10),I(Fr(1,1000))/(w*eps0)); rho2=absc(I(15),I(Fr(2,100))/(w*eps0))
def am1(er,sig): return absc(I(er-1),I(sig)/(w*eps0))
Q=I(9); den=Q*Q-k0sq
d1=k0sq*am1(10,Fr(1,1000))/den; d2=k0sq*am1(15,Fr(2,100))/den
print('rho1',rho1,'rho2',rho2,'d1',d1,'d2',d2)
one=I(1)
assert d1.hi<1 and d2.hi<1
assert rho1.lo>(one+d1).hi and (rho2*(one-d1)).lo>(rho1*(one+d2)).hi
R01=(rho1+one+d1)/(rho1-one-d1)
R12=(rho2*(one+d1)+rho1*(one+d2))/(rho2*(one-d1)-rho1*(one+d2))
x=2*20*den.sqrt()*(one-d1)
EQ_hi=expneg(Fr(x.lo))  # e^{-x} <= e^{-x.lo}
EQ=I(0,EQ_hi.hi)
RQ=(R01+R12*EQ)/(one-R01*R12*EQ)
print('R01',R01,'R12',R12,'EQ<=',float(EQ.hi),'RQ',RQ)
# tail (61): pref = w mu0 sqrt2 l^2/(4 pi k0^2) (1+RQ)[Q e^{-s^2Q^2}/(2s^2) + sqrt(pi) erfc(sQ)/(4 s^3)], s=1,l=10
e81=expneg(81)
sqrt2=I(2).sqrt(); sqpi=PI.sqrt()
erfc9=e81/(I(9)*sqpi)   # erfc(x) <= e^{-x^2}/(x sqrt(pi))
pref=w*mu0*sqrt2*I(100)/(4*PI*k0sq)*(one+RQ)
tail=pref*(Q*e81/2+sqpi*erfc9/4)
print('tail <=',float(tail.hi))
