# Algebra check of sommerfeld_arb.model() with a float backend (not rigorous).
import numpy as np, sys
from scipy.special import j0
from scipy.integrate import quad
sys.path.insert(0,'.')
from sommerfeld_arb import model, optima
class N: pass
N.pi=np.pi; N.r=lambda x: float(x); N.i=1j; N.mu0=None; N.rsqrt=np.sqrt
N.exp=np.exp; N.sin=np.sin; N.cos=np.cos; N.sqrt=lambda z,an: np.sqrt(complex(z))
N.j0=lambda z: j0(float(np.real(z))); N.j0even=lambda qsq,D: j0(np.sqrt(qsq)*D)
def phi(z,shift):
    if abs(z)<=1:
        from math import factorial
        return sum(z**n/factorial(n+shift) for n in range(40))
    return (np.exp(z)-1)/z if shift==1 else (np.exp(z)-1-z)/z**2
N.phi1=lambda z: phi(z,1); N.phi2=lambda z: phi(z,2)
M=model(N)
def ci(f,a,b):
    x,wt=np.polynomial.legendre.leggauss(40); tot=0
    e=np.linspace(a,b,600)
    for u,v in zip(e[:-1],e[1:]):
        tot+=sum(wt*np.array([f((u+v)/2+(v-u)/2*xx,True) for xx in x]))*(v-u)/2
    return tot
Z={}
for D in [0,5,40]:
    Z[D]=M['pre']*(ci(M['f_theta'](D),0,np.pi/2)+ci(M['f_t'](D),0,M['T']))
    print(D,Z[D])
class S: pass
print(optima(Z[0],Z[5],np.sqrt))
