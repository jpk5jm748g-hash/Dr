import sys
from pathlib import Path
import numpy as np
from scipy.special import eval_chebyt
from numpy.polynomial import polynomial as P
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as C
from scipy.linalg import eigh
HERE=Path(__file__).parent
arr=np.load(HERE/'R83_TE0_18x12_15MOMENT_REPAIRED.npz')['E_phi']
N=72
xp,xw=leggauss(N); xp=(xp+1)*.5;xw=xw*.5
yp,yw=leggauss(N)
A=4/.025**2; B=4/.01**2;k=2*np.pi*30e9/299792458
chi=-.5/(1+.03j)*xp
nx,ny=arr.shape
Tu=np.array([C.chebval(2*xp-1,np.eye(nx)[i]) for i in range(nx)])
Tu1=np.array([2*C.chebval(2*xp-1,C.chebder(np.eye(nx)[i])) for i in range(nx)])
Tu2=np.array([4*C.chebval(2*xp-1,C.chebder(np.eye(nx)[i],2)) for i in range(nx)])
Tv=np.array([C.chebval(yp,np.eye(ny)[j]) for j in range(ny)])
Tv2=np.array([C.chebval(yp,C.chebder(np.eye(ny)[j],2)) for j in range(ny)])
F=Tu.T @ arr @ Tv
Hx=(A*(xp*Tu2+2*Tu1).T + (k*k*(1+chi))[:,None]*Tu.T) @ arr @ Tv
Hy=B*Tu.T @ arr @ Tv2
H=Hx+Hy
basis=[]
for p in range(8):
  rr=P.polymul(P.polymul([1,-1],[1,-1]), C.cheb2poly(np.eye(p+1)[p])) # wrong T_p(2x-1) evaluate with cheb below
  rr=(1-xp)**2*eval_chebyt(p,2*xp-1)
  for q in range(5):
    z=(1-yp**2)**2*eval_chebyt(q,yp)*(1+1j*yp)
    # polynomial derivative via exact coefs, target functions
    rawR=P.polymul([1,-2,1],P.polycompanion([0,1]) if False else [1]) if False else None
    # Chebyshev basis poly expanded at 2x-1 by conversion with Polynomial composition
    px=P.Polynomial(C.cheb2poly(np.eye(p+1)[p]))(P.Polynomial([-1,2]))
    polyR=P.Polynomial([1,-2,1])*px
    py=P.Polynomial(C.cheb2poly(np.eye(q+1)[q]))
    polyZ=P.Polynomial([1,0,-2,0,1])*py*P.Polynomial([1,1j])
    R=polyR(xp); Rp=polyR.deriv()(xp); Rpp=polyR.deriv(2)(xp)
    Z=polyZ(yp); Zpp=polyZ.deriv(2)(yp)
    Lw=(A*(xp*Rpp+2*Rp))[:,None]*Z[None,:]+R[:,None]*(B*Zpp+k*k*Z)[None,:]
    W=R[:,None]*Z[None,:]
    quad=(xw[:,None]*yw[None,:])
    n=np.sum(quad*xp[:,None]*np.conj(W)*H)
    basis.append(((p,q),n,Lw))
label=[i[0] for i in basis];ns=np.array([i[1] for i in basis])
K=np.stack([i[2].ravel() for i in basis]); ww=(xw[:,None]*yw[None,:]).ravel()
G=(K.conj()*ww)@K.T
print('hermitian error',np.linalg.norm(G-G.conj().T))
for pp,qq in [(3,3),(5,4),(8,5)]:
 inds=[i for i,(p,q) in enumerate(label) if p<pp and q<qq]
 M=G[np.ix_(inds,inds)]
 n=ns[inds]
 mine,maxe=np.linalg.eigvalsh(M)[[0,-1]]
 # G = [[int conj(LWi)*LWj]] ; n_i=int conj(Wi) H
 a=np.linalg.solve(M,n)
 lb=np.sqrt(np.real(np.vdot(n,a)))
 print('dims',pp,qq,'min,max eigen',mine,maxe,'cond',maxe/mine,'optimal lower',lb)
 if pp==8 and qq==5:
  np.savez_compressed(HERE/'R83_OPTIMIZED_TEST.npz',labels=np.array([label[i] for i in inds]), coeffs=a,lower=lb)
  j=np.argsort(abs(a))[-10:][::-1]
  print('largest dual coeffs',[(label[inds[x]],a[x]) for x in j]);print('Ns',sorted([(label[i],abs(ns[i])) for i in range(len(ns))],key=lambda x:-x[1])[:6])
