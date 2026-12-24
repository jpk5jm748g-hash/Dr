# Independent double-precision check of the sheet flux S(theta) by graded Gauss-Legendre quadrature
import numpy as np
mu=4e-7*np.pi; kap=1.7; psia=1.7447613189
C=2*psia/(3*kap*mu)
def G(R,Z,Rs,Zs):
    D=(R+Rs)**2+(Z-Zs)**2; u=((R-Rs)**2+(Z-Zs)**2)/D; m=1-u
    a=np.ones_like(u); b=np.sqrt(u); T=np.zeros_like(u); p=1.0
    for _ in range(30):
        c=(a-b)/2; a,b=(a+b)/2,np.sqrt(a*b); p*=2; T+=p*c*c
    K=np.pi/(2*a)
    return mu*np.sqrt(R*Rs)*K*T/(np.sqrt(m)*2*np.pi)
def gam(t): return np.sqrt(9+6*np.cos(t)), kap*np.sin(t)
def f(t): return C*(9*np.sin(t)**2/(9+6*np.cos(t))+kap**2*np.cos(t)**2)
x,w=np.polynomial.legendre.leggauss(40)
def S(th):
    R0,Z0=gam(th); tot=0.0
    edges=[np.pi*0.5**k for k in range(0,40)]+[0.0]
    for sgn in (1,-1):
        for a,b in zip(edges[1:],edges[:-1]):
            d=(a+b)/2+(b-a)/2*x; ph=th+sgn*d
            R,Z=gam(ph); tot+=np.sum(w*(b-a)/2*G(R0,Z0,R,Z)*f(ph))
    return tot
r=[l.split() for l in open('r256.txt')]
for j in [0,17,64,100,128,200]:
    th=2*np.pi*j/256
    print(j, S(th), float.fromhex(r[j][3]), float.fromhex(r[j][4]))
