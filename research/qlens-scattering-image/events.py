"""Event-by-event image of the pair correlation of a nuclear charge distribution (two-parameter Fermi density, c=6.62 fm, a=0.55 fm).
Each scattered probe with momentum transfer q contributes w(q)/m(q) cos(q.r) / ((2 pi)^3 Phi).  Compared with the exact band-limited correlation and the Bernstein bound."""
import numpy as np, json, math
from numba import njit, prange
rng=np.random.default_rng(20261230)
r=np.linspace(1e-4,20,20001); rho=1/(1+np.exp((r-6.62)/.55)); dr=r[1]-r[0]; rho/=4*np.pi*np.trapezoid(rho*r*r,r)
qg=np.linspace(1e-4,2.5,5001); F=np.array([4*np.pi*np.trapezoid(rho*r*r*np.sinc(q*r/np.pi),r) for q in qg]); S=F**2
m=1/(qg**2+.04)**2; w=np.exp(-qg**2/(2*.8**2)); dq=qg[1]-qg[0]
rate=4*np.pi*qg**2*m*S; I=np.trapezoid(rate,qg)          # events per unit Phi
g=np.linspace(-18,18,73); X,Y=np.meshgrid(g,g,indexing='ij'); R=np.hypot(X,Y).ravel()
C=lambda R:np.array([np.trapezoid(4*np.pi*qg**2*w*S*np.sinc(qg*x/np.pi),qg) for x in R])/(2*np.pi)**3
ex=C(R)
@njit(parallel=True,fastmath=True)
def img(q,W,X,Y):
    o=np.zeros(len(X))
    for j in prange(len(X)):
        s=0.
        for i in range(len(W)): s+=W[i]*math.cos(q[i,0]*X[j]+q[i,1]*Y[j])
        o[j]=s
    return o
cdf=np.concatenate([[0],np.cumsum((rate[1:]+rate[:-1])/2*dq)]); cdf/=cdf[-1]; res=[]; ims={}
M=73**3; delta=.01; L=math.log(2*M/delta)
for N in (10**4,10**5,10**6,10**7):
    Phi=N/I; errs=[]
    for rep in range(3 if N<10**7 else 1):
        n=rng.poisson(N); q=np.interp(rng.random(n),cdf,qg); ct=2*rng.random(n)-1; ph=2*np.pi*rng.random(n); st=np.sqrt(1-ct*ct); v=np.stack([q*st*np.cos(ph),q*st*np.sin(ph)],1)
        W=np.exp(-q*q/(2*.64))*(q*q+.04)**2/((2*np.pi)**3*Phi); im=img(v,W,X.ravel(),Y.ravel()); errs.append(np.abs(im-ex).max())
    V=np.trapezoid(4*np.pi*qg**2*w**2*S/m,qg)/((2*np.pi)**6*Phi); B=(w/m).max()/((2*np.pi)**3*Phi); bd=math.sqrt(2*V*L)+B*L/3
    res.append(dict(N=N,max_error=errs,bound=bd,peak=ex.max())); ims[str(N)]=im; print(json.dumps(res[-1]),flush=True)
np.savez_compressed('image.npz',g=g,exact=ex.reshape(73,73),q=qg,F=F,**{'N'+k:v.reshape(73,73) for k,v in ims.items()}); json.dump(res,open('events.json','w'),indent=1)
# rerun: print result to log
