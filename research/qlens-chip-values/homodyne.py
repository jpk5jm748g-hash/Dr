"""Setting of Section 98.3 on the mesh with 86 splitters (two couplers) and 70 exchange elements (three couplers), couplers with errors: search over the 312 heater phases."""
import numpy as np,time,sys
from tolerance import E,BS
from robust import swap
from scipy.optimize import minimize
N=len(E); I=[e[0] for e in E]; W=np.zeros((28,4))
for i in range(4): W[2*i,i]=W[2*i+1,i]=.5
def seqs(dl):   # physical order of couplers and phases of each element: list of matrices and phase indices
    o=[]
    for n in range(N):
        if swap[n]: o+=[(I[n],BS(dl[n][0]),n),(I[n],BS(dl[n][1]),N+n),(I[n],BS(dl[n][2]),None)]      # coupler, then phase
        else: o+=[(I[n],np.eye(2),N+n),(I[n],BS(dl[n][0]),n),(I[n],BS(dl[n][1]),None)]
    return o
def cost(p,o):
    V=np.zeros((28,4),complex); V[:4]=np.eye(4); h=[]
    for i,M,q in o:
        x=M@V[[i,i+1]]
        if q is not None: x[0]*=np.exp(1j*p[q])
        V[[i,i+1]]=x; h.append(x[0].copy() if q is not None else None)
    d=abs(V)**2-W; f=(d**2).sum(); G=4*d*V; g=np.zeros(2*N)
    for (i,M,q),x in zip(reversed(o),reversed(h)):
        y=G[[i,i+1]].copy()
        if q is not None: g[q]=np.real(np.vdot(y[0],1j*x)); y[0]*=np.exp(-1j*p[q])
        G[[i,i+1]]=M.conj().T@y
    return f,g
if __name__=='__main__':
    rng=np.random.default_rng(1); o=seqs(np.zeros((N,3))); p=rng.normal(size=2*N); f,g=cost(p,o); v=rng.normal(size=2*N); print('gradient',(cost(p+1e-6*v,o)[0]-cost(p-1e-6*v,o)[0])/2e-6,g@v)
    for com,ind in ((0,0),(.05,.02),(-.05,.02),(.1,.02),(-.1,.02)):
        o=seqs(com+rng.normal(0,1,(N,3))*ind); best=None; t=time.time()
        for tr in range(8):
            r=minimize(cost,rng.uniform(-3,3,2*N),args=(o,),jac=True,method='L-BFGS-B',options=dict(maxiter=3000,maxfun=4000,ftol=1e-18,gtol=1e-12))
            if best is None or r.fun<best: best=r.fun
            if best<1e-14: break
        print('HOMODYNE couplers %.2f +- %.2f rad: largest deviation of a power <= %.1e (%d starts, %.0fs)'%(com,ind,best**.5,tr+1,time.time()-t),flush=True)
