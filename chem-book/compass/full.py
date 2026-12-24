"""lifetime-integrated singlet yield of the full model of study 1.2: solve A X = b with a residual bound.
usage: full.py angle_deg [nuclei e.g. 01234567] [tlimit s]"""
import sys,time,os
import numpy as np,scipy.linalg as la
from model import *
ang=float(sys.argv[1])*np.pi/180;sel=[int(c) for c in (sys.argv[2] if len(sys.argv)>2 else '01234567')];TL=float(sys.argv[3]) if len(sys.argv)>3 else 960
t0=time.time();s=Sys(sel);d=s.d;Z=d//4;B=(.05*np.sin(ang),0,.05*np.cos(ang));PS=s.PS().tocsr();PSr=PS.real.tocsr()
H=[s.H(c,B).tocsr() for c in(0,1)];H=[(h+h.conj().T).tocsr()/2 for h in H]
EL=[(0,.4),(1,.6)];DN=.15;R=(.4+.6)/4+DN*sum(n[2]*(n[2]+1) for n in s.N)
def jump(X):
    """sum of all jump gain terms, via local reshapes"""
    Y=np.zeros_like(X);D=s.dims
    for k,n in enumerate(D):
        a=int(np.prod(D[:k]));c=int(np.prod(D[k+1:]));T4=X.reshape(a,n,c,a,n,c);Y4=Y.reshape(a,n,c,a,n,c)
        ops=[(s.loc[k][2],EL[k][1])] if k<2 else [(s.loc[k][q],DN) for q in range(3)]
        # superoperator S[i,j;p,q]=sum g L[i,p] conj(L[j,q])
        S=sum(g*np.einsum('ip,jq->ijpq',L,L.conj()) for L,g in ops)
        for i in range(n):
            for j in range(n):
                for p in range(n):
                    for q in range(n):
                        v=S[i,j,p,q]
                        if abs(v)>1e-15:Y4[:,i,:,:,j,:]+=X.dtype.type(v)*T4[:,p,:,:,q,:]
    return Y
KB=[(3*KST[c][1]+KST[c][0])/4 for c in(0,1)]
def comm(h,X):
    Y=h@X;return Y,Y-Y.conj().T   # valid for Hermitian X: hX-(hX)^dagger = [h,X]
def Aop(X,Hs):
    """A X = -L X for Hermitian blocks"""
    out=[]
    for c in(0,1):
        _,C=comm(Hs[c],X[c]);P=PSr.astype(X[c].real.dtype)@X[c];P=P+P.conj().T
        Y=1j*C+(KST[c][1]+R+SW[c])*X[c]+.5*(KST[c][0]-KST[c][1])*P-jump(X[c])-SW[1-c]*X[1-c];out.append(Y.astype(X[c].dtype))
    return out
print('dimension',d,'R',R,'setup',round(time.time()-t0),flush=True)
EV=[]
for c in(0,1):
    w,V=la.eigh(H[c].toarray(),driver='evd',overwrite_a=True,check_finite=False);EV.append((w,V.astype(np.complex64)))
    print('eig',c,round(time.time()-t0),flush=True)
def prec(X):
    out=[]
    for c in(0,1):
        w,V=EV[c];Y=V.conj().T@(X[c]@V);Y/=((KB[c]+R+SW[c])+1j*(w[:,None]-w[None,:])).astype(np.complex64);Y=V@Y@V.conj().T;out.append((Y+Y.conj().T)/2)
    return out
dot=lambda a,b:sum(float(np.vdot(x,y).real) for x,y in zip(a,b))
nrm=lambda a:np.sqrt(sum(float(np.linalg.norm(x.ravel()))**2 for x in a))
Hs=[h.astype(np.complex64) for h in H]
def fgmres(r,m,tol):
    """right-preconditioned GMRES over the real inner product, single precision"""
    be=nrm(r);Q=[[(x/be).astype(np.complex64) for x in r]];ZZ=[];Hm=np.zeros((m+1,m))
    for k in range(m):
        z=prec(Q[k]);ZZ.append(z);w=Aop(z,Hs)
        for j in range(k+1):
            h=dot(Q[j],w);Hm[j,k]=h
            for x,y in zip(w,Q[j]):x-=np.complex64(h)*y
        h=nrm(w);Hm[k+1,k]=h;e=np.zeros(k+2);e[0]=be;y,res,_,_=np.linalg.lstsq(Hm[:k+2,:k+1],e,rcond=None);rr=np.linalg.norm(Hm[:k+2,:k+1]@y-e)/be
        print('  it',k,'rel',f'{rr:.2e}',round(time.time()-t0),flush=True)
        if rr<tol or time.time()-t0>TL:break
        Q.append([x/np.float32(h) for x in w])
    return [sum(np.complex64(a)*z[c] for a,z in zip(y,ZZ)) for c in(0,1)]
b=[(PS/Z).toarray().astype(complex),np.zeros((d,d),complex)];X=[np.zeros((d,d),complex) for _ in(0,1)];pi=(3/11,8/11)
def report(X):
    A=Aop(X,H);r=[x-y for x,y in zip(b,A)]
    p=sum(KST[c][0]*float((PSr.multiply(X[c].real)).sum()) for c in(0,1));pt=sum(KST[c][1]*(float(np.trace(X[c]).real)-float((PSr.multiply(X[c].real)).sum())) for c in(0,1))
    # |p-p~| <= ||F||_{pi,*} ||r||_pi / k*,  F=(k0S PS,k1S PS)
    Fn=np.sqrt(sum(pi[c]*KST[c][0]**2*Z for c in(0,1)));rn=np.sqrt(sum(np.linalg.norm(r[c])**2/pi[c] for c in(0,1)));ha=max(abs(h).sum(1).max() for h in H)
    xn=np.sqrt(sum(np.linalg.norm(X[c])**2/pi[c] for c in(0,1)));rd=2.**-52*200*(2*ha+20)*xn*np.sqrt(max(np.diff(h.indptr).max() for h in H))
    print(f'YIELD angle {sys.argv[1]} nuclei {len(sel)} p {p:.13f} triplet {pt:.13f} sum {p+pt:.13f} residual {rn:.3e} bound {Fn*(rn+rd)/.7:.3e} (rounding part {Fn*rd/.7:.1e})',round(time.time()-t0),flush=True);return r
r=b
for o in range(4):
    if time.time()-t0>TL:break
    dx=fgmres(r,14,3e-6)
    for c in(0,1):X[c]+=dx[c];X[c]=(X[c]+X[c].conj().T)/2
    r=report(X)
    if nrm(r)<1e-11:break
