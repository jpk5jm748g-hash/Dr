"""Space-time film of the vacuum correlation of a heavy field from recorded invariant masses.
Kernel (hbar=c=1): K(mu;r,t) = int d^3p/((2pi)^3 2w) exp(i p.r - i w t) exp(-w^2 tau^2),  w^2=p^2+mu^2.
Checks: (1) tau->0, spacelike: mu K1(mu d)/(4 pi^2 d); (2) free massless fermion trace 2/(pi^4 d^6);
(3) events of the charm current: largest error against the Bernstein bound."""
import numpy as np, json, base64, zlib
from scipy.special import k1
from numpy.polynomial.legendre import leggauss
def kern(mu,r,t,tau,n=1200):
    # returns array [len(mu), len(points)]
    x,w=leggauss(n); pm=6.5/tau; p=(x+1)*pm/2; w=w*pm/2
    out=[]
    for m in np.atleast_1d(mu):
        om=np.sqrt(p*p+m*m); s=np.sinc(np.outer(r,p)/np.pi)
        out.append((s*np.exp(-1j*np.outer(t,om)))@(w*p*p/om*np.exp(-om**2*tau**2))/(4*np.pi**2))
    return np.array(out)
def dump(name,a): print('ARR',name,a.shape,base64.b64encode(zlib.compress(np.asarray(a,np.float32).tobytes(),9)).decode(),flush=True)
# check 1
for d in (1.,2.,3.):
    k=kern([1.],np.array([d]),np.array([0.]),.03,6000)[0,0].real; e=k1(d)/(4*np.pi**2*d); print('check1',d,k,e,k/e-1)
# check 2: (1/4pi^2) int ds s R mu K1/(4 pi^2 d), R=1
x,w=leggauss(400); m=(x+1)*30; w=w*30
print('check2',np.sum(w*2*m*m*m*m*k1(m))/(16*np.pi**4)*(np.pi**4/2))
# Higgs film
hc=0.1973269804 # GeV fm
M=125.20; u=hc/M # fm
R=np.linspace(0,6,61); Tt=np.linspace(0,6,61); rr,tt=np.meshgrid(R,Tt)
K=kern([1.],rr.ravel(),tt.ravel(),.35)[0].reshape(rr.shape)
print('higgs unit fm',u,'C(0,0)*M^2 GeV^2',K[0,0].real*M*M,'W at r=hbar/Mc',M*M*k1(1)/(4*np.pi**2),'sqrt',M*np.sqrt(k1(1))/(2*np.pi)); dump('higgs_re',K.real/K[0,0].real)
# charm current: continuum with threshold + psi, psi'
al=1/137.036; mc=1.27; mD=1.8648
def Rc(E):
    v=np.sqrt(np.clip(1-(2*mD)**2/E**2,0,None)); return 4/3*v*(3-v*v)/2
res=[(3.0969,5.53e-6),(3.6861,2.33e-6)]           # mass, electronic width (GeV)
Emin,Emax=3.0,11.0; tau=0.25                       # GeV^-1 -> 0.049 fm
R2=np.linspace(0,1.0,51); T2=np.linspace(0,1.0,51); r2,t2=np.meshgrid(R2,T2); r2=r2.ravel()/hc; t2=t2.ravel()/hc
Eg=np.linspace(Emin,Emax,641); Kg=kern(Eg,r2,t2,tau,500)   # table in E
sig=lambda E:4*np.pi*al**2/(3*E*E)
f=lambda E:E*E/(4*np.pi**2)*2*E/sig(E)                # weight per event/(luminosity per GeV), times K
# exact film: int dE lum*sig*R*f*K/lum
x,w=leggauss(4000); E=Emin+(x+1)*(Emax-Emin)/2; w=w*(Emax-Emin)/2
def Ki(E):
    j=np.clip(((E-Emin)/(Emax-Emin)*640).astype(int),0,639); a=(E-Eg[j])/(Eg[1]-Eg[0]); return (1-a)[:,None]*Kg[j]+a[:,None]*Kg[j+1]
rate=sig(E)*Rc(E); ex=(w*rate*f(E))@Ki(E)
aw=[]                                                # resonances: int sigma dE = 6 pi^2 Gee/M^2
for m,g in res: a=6*np.pi**2*g/m**2; aw.append(a); ex=ex+a*f(np.array([m]))[0]*Ki(np.array([m]))[0]
tot=np.sum(w*rate)+sum(aw); print('fractions cont,psi,psi2',np.sum(w*rate)/tot,aw[0]/tot,aw[1]/tot,'max',ex.real.max(),'at0',ex[0])
K0=lambda E:np.interp(E,Eg,Kg[:,0].real)
V1=np.sum(w*rate*(f(E)*K0(E))**2)+sum(a*(f(m)*K0(m))**2 for (m,g),a in zip(res,aw)); B1=max((f(E)*K0(E)).max(),*(f(m)*K0(m) for m,g in res))
dump('charm_exact',ex.reshape(51,51).real/ex[0].real)
rng=np.random.default_rng(7); cdf=np.cumsum(w*rate); cdf/=cdf[-1]; pc=np.sum(w*rate)/tot
for N in (10**3,10**4,10**5,10**6):
    lum=N/tot; Lam=np.log(4*51*51/.01); bd=np.sqrt(2*V1*Lam/lum)+B1*Lam/(3*lum); er=[]
    for run in range(8 if N<10**6 else 4):
        n=rng.poisson(N); q=rng.random(n); est=np.zeros(len(r2),complex)
        c=np.sum(q<pc); Ev=np.interp(rng.random(c),cdf,E); 
        for i in range(0,c,20000): z=Ev[i:i+20000]; est+=(f(z)@Ki(z)) if 0 else f(z)@Ki(z)
        n1=rng.binomial(n-c,aw[0]/(aw[0]+aw[1]))
        for (m,g),k in zip(res,(n1,n-c-n1)): est+=k*f(m)*Ki(np.array([m]))[0]
        est/=lum; er.append(max(abs((est-ex).real).max(),abs((est-ex).imag).max())/ex[0].real)
        if run==0 and N==10**4: dump('charm_1e4',est.reshape(51,51).real/ex[0].real)
    print('EV',json.dumps(dict(N=N,err=er,bound=bd/ex[0].real)),flush=True)
# gravity numbers
hb,G,c=1.054571817e-34,6.67430e-11,2.99792458e8
for fr in (2*1/8834.53,100.): 
    o=2*np.pi*fr; print('GRAV f',fr,'S_E',8*hb*G*o**5/5/c**5,'sqrt S_h one-sided',np.sqrt(16*hb*G*o/5/c**5))
h=np.sqrt(16*hb*G*2*np.pi*100/5/c**5*100); print('band 100 Hz h',h,'ratio',h/1e-22,'gates',(1e-22/h)**4)
