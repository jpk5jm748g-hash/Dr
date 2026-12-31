"""Theorem 100.7: state before a loss of any size.  Check of the bound and of the cost."""
import numpy as np,itertools
from math import comb,log,exp,sqrt,factorial,e
from scipy.stats import binom
def kappa(a,K): return np.array([1.]+[(-1)**l*(1+a)**l*sum(comb(k-1,l-1)*a**(2*k-l) for k in range(l,K+1)) for l in range(1,K+1)])
def bound(d,eta,K):
    a=1-eta
    if d==0: return a**(K+1)/eta
    s=0.
    for k in range(K+1,K+4000): t=min((r**-k*((1+a*r)/(eta*(1-r)))**d for r in (k/(k+d),k/(k+2*d),k/(k+.5*d))))*a**k; s+=t
    return s
# ---- photon numbers of one mode
N=600; n=np.arange(N)
S={'thermal, mean 5':(5/6.)**n/6.,'Fock 3':(n==3)*1.,'coherent, mean 4':np.array([exp(-4.+k*log(4.)-sum(log(i) for i in range(1,k+1))) for k in n])}
for eta in (.42,.27,.1):
    for nm,p in S.items():
        q=np.array([(p*binom.pmf(j,n,eta)).sum() for j in range(60)])
        for m in (0,1,2):
            for K in (10,20):
                k=kappa(1-eta,K); h=np.array([eta**-m*comb(m+l,l)*q[m+l] for l in range(K+1)]); r=abs(k@h-p[m]); b=bound(m,eta,K); assert r<=b*(1+1e-9)+1e-9*abs(k).max(); print('ONE eta %.2f %s p_%d K %d error %.1e bound %.1e'%(eta,nm,m,K,r,b))
# ---- cost: weights f(j) of the count j with the smallest range R for a given bias, for every distribution of photon numbers (linear program; the theorem shows that a solution exists)
from scipy.optimize import linprog
def best(eta,m,eps,J,Nm=700):
    ns=np.unique(np.concatenate([np.arange(0,120),np.round(np.geomspace(120,Nm,60)).astype(int)])); B=binom.pmf(np.arange(J+1)[None],ns[:,None],eta); t=(ns==m)*1.
    A=np.vstack([np.hstack([B,np.zeros((len(ns),1))]),np.hstack([-B,np.zeros((len(ns),1))]),np.hstack([np.eye(J+1),-np.ones((J+1,1))]),np.hstack([-np.eye(J+1),-np.ones((J+1,1))])]); b=np.concatenate([t+eps,-t+eps,np.zeros(2*J+2)])
    r=linprog(np.r_[np.zeros(J+1),1.],A_ub=A,b_ub=b,bounds=[(None,None)]*(J+1)+[(0,None)],method='highs'); 
    if r.status: return None
    f=r.x[:-1]; nn=np.arange(0,3000); bias=abs(binom.pmf(np.arange(J+1)[None],nn[:,None],eta)@f-(nn==m)).max(); return abs(f).max(),bias
for eta in (.42,.27,.1):
    for m in (0,1,2):
        for eps in (.01,.03):
            o=None
            for fr in (.3,.5,.7):
                for J in (12,20,30,45):
                    q=best(eta,m,eps*fr,J)
                    if q and q[1]<.95*eps: T=2*q[0]**2*log(2/.01)/(eps-q[1])**2; o=min(o,(T,J,q[0],q[1])) if o else (T,J,q[0],q[1])
            if o: print('COST eta %.2f p_%d error %.2f with 99 %%: gates %.1e = %.2g s, counts up to %d, largest weight %.3g, bias %.1e'%(eta,m,eps,o[0],o[0]/1.667e7,*o[1:]),flush=True)
# ---- two modes, all elements with at most one photon, state without a photon limit (two-mode squeezed vacuum mixed with a displaced part)
D=26; r=np.random.default_rng(1); lam=.75
v=np.zeros((D,D),complex)
for k in range(D): v[k,k]=sqrt(1-lam**2)*lam**k
al,be=1.1,.7j; c=np.array([[exp(-(abs(al)**2+abs(be)**2)/2)*al**i*be**j/sqrt(factorial(i)*factorial(j)) for j in range(D)] for i in range(D)])
psi=(v+.6*np.exp(.4j)*c).ravel(); psi/=np.linalg.norm(psi); P=psi.reshape(D,D)
for eta in (.42,.27):
    a=1-eta; K=24; B=np.array([[sqrt(comb(i+l,l)*a**l)*eta**(i/2) if i+l<D else 0 for l in range(D)] for i in range(D)])   # amplitude <i| after losing l photons
    def el(m,mp):   # <m|rho_eta|m'>
        s=0
        for l1 in range(D-max(m[0],mp[0])):
            for l2 in range(D-max(m[1],mp[1])): s+=B[m[0],l1]*B[m[1],l2]*P[m[0]+l1,m[1]+l2]*np.conj(B[mp[0],l1]*B[mp[1],l2]*P[mp[0]+l1,mp[1]+l2])
        return s
    kk=kappa(a,K); w=0; wb=0
    for m,mp in itertools.product([(0,0),(1,0),(0,1)],repeat=2):
        d=(sum(m)+sum(mp))/2; h=[eta**-d*sum(sqrt(comb(m[0]+x,x)*comb(m[1]+l-x,l-x)*comb(mp[0]+x,x)*comb(mp[1]+l-x,l-x))*el((m[0]+x,m[1]+l-x),(mp[0]+x,mp[1]+l-x)) for x in range(l+1) if max(m[0],mp[0])+x<D and max(m[1],mp[1])+l-x<D) for l in range(K+1)]
        x=abs(sum(a_*b_ for a_,b_ in zip(kk,h))-P[m]*np.conj(P[mp])); w=max(w,x); wb=max(wb,bound(d,eta,K))
    print('TWO MODES eta %.2f K %d: largest error of the nine elements %.1e, bound %.1e'%(eta,K,w,wb),flush=True)
