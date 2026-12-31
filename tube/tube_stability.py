"""Linearized dynamics about the laminar flow P=2U(1-x^2/a^2-y^2/b^2) of the straight elliptical tube (nominal section and flow of the 64 tubes).
Exactly solenoidal no-slip polynomials, one wave number k along the tube.  growth: largest real part of the spectrum (1/s).
inv: norm of the inverse of the steady linearized operator from the dual space to the energy space |w|_a^2 = mu int |grad w|^2.
usage: N shard nshards"""
import numpy as np,sys
from math import *
from numpy.polynomial import legendre,chebyshev as C
mu,rho,a,b,R=.00089,997.,.002,.0015,.12;U=(1/3600/64)/(pi*a*b);ELL=2*pi*R
def setup(N):
    nr,nt=N+4,4*N+16;x,wx=legendre.leggauss(nr);r=(x+1)/2;wr=wx/2*r;t=np.arange(nt)*2*pi/nt;Rr,Tt=np.meshgrid(r,t,indexing='ij');X=(Rr*np.cos(Tt)).ravel();Y=(Rr*np.sin(Tt)).ravel();W=(wr[:,None]*np.full(nt,2*pi/nt)).ravel()*a*b
    idx=[(i,j) for i in range(N+1) for j in range(N+1-i)]
    def T(z): return [C.chebval(z,np.eye(N+1)[i]) for i in range(N+1)],[C.chebval(z,C.chebder(np.eye(N+1)[i])) if i else 0*z for i in range(N+1)],[C.chebval(z,C.chebder(np.eye(N+1)[i],2)) if i>1 else 0*z for i in range(N+1)]
    def basis(X,Y):
        A,A1,A2=T(X);B,B1,B2=T(Y);b0=1-X*X-Y*Y;o=[[] for _ in range(6)]
        for i,j in idx:
            g,gx,gy,gxx,gxy,gyy=A[i]*B[j],A1[i]*B[j],A[i]*B1[j],A2[i]*B[j],A1[i]*B1[j],A[i]*B2[j]
            for q,v in zip(o,(b0*g,b0*gx-2*X*g,b0*gy-2*Y*g,b0*gxx-4*X*gx-2*g,b0*gxy-2*X*gy-2*Y*gx,b0*gyy-4*Y*gy-2*g)): q.append(v)
        return [np.array(q) for q in o]
    F=basis(X,Y);G=(F[1]*W)@F[1].T/a/a+(F[2]*W)@F[2].T/b/b;lam,V=np.linalg.eigh(G);kp=lam>1e-13*lam[-1];Q=(V[:,kp]/lam[kp]**.5).T;n0=int(kp.sum())
    f,fx,fy,fxx,fxy,fyy=[Q@q for q in F];fx=fx/a;fy=fy/b;fxx=fxx/a/a;fxy=fxy/a/b;fyy=fyy/b/b
    tb=np.arange(4*N+16)*2*pi/(4*N+16);H=basis(np.cos(tb),np.sin(tb));Bd=np.concatenate([Q@H[1]/a,Q@H[2]/b]).T;_,s,vt=np.linalg.svd(Bd);Z=vt[(s>1e-9*s[0]).sum():].T
    w1=Z.T@np.concatenate([f,0*f]);w2=Z.T@np.concatenate([0*f,f]);d=Z.T@np.concatenate([fx,fy]);dx=Z.T@np.concatenate([fxx,fxy]);dy=Z.T@np.concatenate([fxy,fyy]);g1x=Z.T@np.concatenate([fx,0*f]);g1y=Z.T@np.concatenate([fy,0*f]);g2x=Z.T@np.concatenate([0*f,fx]);g2y=Z.T@np.concatenate([0*f,fy])
    M=lambda p,q,w=1.:(p*W*w)@q.T
    P=2*U*(1-X*X-Y*Y);gw=w1*(-4*U*X/a)+w2*(-4*U*Y/b)
    return dict(K0=M(g1x,g1x)+M(g1y,g1y)+M(g2x,g2x)+M(g2y,g2y),M0=M(w1,w1)+M(w2,w2),D1=M(dx,dx)+M(dy,dy),D0=M(d,d),P0=M(w1,w1,P)+M(w2,w2,P),PD=M(d,d,P),G=M(d,gw))
def solve(S,k,eig=True):
    K=S['K0']+k*k*S['M0']+(S['D1']+k*k*S['D0'])/k/k;MM=S['M0']+S['D0']/k/k;N=1j*k*(S['P0']+S['PD']/k/k)-1j/k*S['G'];L=mu*K+rho*N
    Rr=np.linalg.cholesky(mu*K);T=np.linalg.solve(Rr,np.linalg.solve(Rr,L).conj().T).conj().T;s=np.linalg.svd(T,compute_uv=False);gr=np.nan
    if eig: Rm=np.linalg.cholesky(MM);E=np.linalg.solve(Rm,np.linalg.solve(Rm,L).conj().T).conj().T;gr=-np.linalg.eigvals(E).real.min()/rho
    return gr,1/s[-1]
if __name__=='__main__':
    N,sh,ns=map(int,sys.argv[1:4]);S=setup(N);kE=4.2807e-5*2*rho*U/mu # beyond this energy decays
    ks=np.r_[pi/ELL*np.arange(1,13),np.geomspace(14*pi/ELL,3/b,36),np.geomspace(2300,27000,16)];print('N',N,'dim',len(S['K0']),'U',U,'Re',rho*U*2*sqrt(a*b)/mu,'visc rate',mu/rho/b/b,flush=True)
    for k in ks[sh::ns]: g,m=solve(S,k);print('K %.4f ka %.4f growth %.6f inv %.4f'%(k,k*a,g,m),flush=True)
