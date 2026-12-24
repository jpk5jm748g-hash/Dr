import numpy as np
from scipy.optimize import brentq
exec(open('e441f.py').read().split("from scipy.integrate")[0])
def mesh(a,b,dense_at,M=4000):
    # geometric toward dense_at end
    t=np.linspace(0,1,M+1)
    w=(np.expm1(12*t)/np.expm1(12))
    return (a+(b-a)*w) if dense_at=='a' else (b-(b-a)*w)[::-1]
def integ(f,x):
    y=f(x); return np.sum(np.diff(x)*0.5*(y[1:]+y[:-1]))
def tauD(f2,C):
    A=C+K*(n(f2)+p(f2))-2*Q*HD(f2)
    x=mesh(f2,phR,'b')
    if A+2*Q*HD(phR)<=0: return 1.0
    return integ(lambda u:1/np.sqrt(A+2*Q*HD(u)),x)
def tauA(f1,C):
    A=C+K*(n(f1)+p(f1))-2*Q*HA(f1)
    x=mesh(phL,f1,'a')
    if A+2*Q*HA(phL)<=0: return 1.0
    return integ(lambda u:1/np.sqrt(A+2*Q*HA(u)),x)
def tauC(f1,f2,C):
    x1=np.linspace(f1,0,20001); x2=np.linspace(0,f2,20001)
    fun=lambda u:1/np.sqrt(C+K*(n(u)+p(u)))
    return integ(fun,x1)+integ(fun,x2)
def ph2(C): return brentq(lambda f:tauD(f,C)-d, 0.0, phR-1e-9, xtol=1e-15)
def ph1(C): return brentq(lambda f:tauA(f,C)-d, phL+1e-9, 0.0, xtol=1e-15)
def h(C): f1=ph1(C); f2=ph2(C); return tauC(f1,f2,C)-Lc
for C in [1e8,2e8,2.6e8,3e8,4e8]:
    print(C,h(C))
Cs=brentq(h,1e8,4e8,rtol=1e-13)
f1=ph1(Cs); f2=ph2(Cs)
E1=np.sqrt(Cs+K*(n(f1)+p(f1))); E2=np.sqrt(Cs+K*(n(f2)+p(f2)))
print("C*",Cs,"Emin",np.sqrt(Cs+2*K*ni),"phi1",f1,"phi2",f2,"E1",E1,"E2",E2)
AD=Cs+K*(n(f2)+p(f2))-2*Q*HD(f2); print("Eterm_R^2",AD+2*Q*HD(phR))
AA=Cs+K*(n(f1)+p(f1))-2*Q*HA(f1); print("Eterm_L^2",AA+2*Q*HA(phL))
