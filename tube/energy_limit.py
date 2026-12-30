"""Largest production of energy by disturbances of the laminar profile P=2(1-x^2/a^2-y^2/b^2) in a straight elliptical tube.
Theta = sup over solenoidal no-slip w of -int (w_perp.grad P) w_z / int |grad w|^2 (Rayleigh-Ritz with polynomials, wave number k along the tube).
Then the closed-form constants of Theorem H.48 for the curved and twisted tube."""
import numpy as np,sys
from math import *
from numpy.polynomial import legendre
def theta(a,b,k,N,Q=None):
    nr,nt=N+3,4*N+12;x,wx=legendre.leggauss(nr);r=(x+1)/2;wr=wx/2*r;t=np.arange(nt)*2*pi/nt;Rr,Tt=np.meshgrid(r,t,indexing='ij');X=(Rr*np.cos(Tt)).ravel();Y=(Rr*np.sin(Tt)).ravel();W=(wr[:,None]*np.full(nt,2*pi/nt)).ravel()*a*b
    idx=[(i,j) for i in range(N+1) for j in range(N+1-i)]
    # orthogonal-ish basis: products of Chebyshev polynomials times (1-rho^2); values and derivatives up to second order in (x/a, y/b)
    from numpy.polynomial import chebyshev as C
    def T(z):
        V=[C.chebval(z,np.eye(N+1)[i]) for i in range(N+1)];D=[C.chebval(z,C.chebder(np.eye(N+1)[i])) if i else 0*z for i in range(N+1)];D2=[C.chebval(z,C.chebder(np.eye(N+1)[i],2)) if i>1 else 0*z for i in range(N+1)];return V,D,D2
    def basis(X,Y):
        A,A1,A2=T(X);B,B1,B2=T(Y);b0=1-X*X-Y*Y;f=[];fx=[];fy=[];fxx=[];fxy=[];fyy=[]
        for i,j in idx:
            g,gx,gy,gxx,gxy,gyy=A[i]*B[j],A1[i]*B[j],A[i]*B1[j],A2[i]*B[j],A1[i]*B1[j],A[i]*B2[j]
            f.append(b0*g);fx.append(b0*gx-2*X*g);fy.append(b0*gy-2*Y*g);fxx.append(b0*gxx-4*X*gx-2*g);fxy.append(b0*gxy-2*X*gy-2*Y*gx);fyy.append(b0*gyy-4*Y*gy-2*g)
        return [np.array(q) for q in(f,fx,fy,fxx,fxy,fyy)]
    f,fx,fy,fxx,fxy,fyy=basis(X,Y);n=len(idx);fx/=a;fy/=b;fxx/=a*a;fxy/=a*b;fyy/=b*b
    tb=np.arange(4*N+8)*2*pi/(4*N+8);_,gx,gy,*_=basis(np.cos(tb),np.sin(tb));Bd=np.concatenate([gx/a,gy/b]).T;u,s,vt=np.linalg.svd(Bd);rk=(s>1e-10*s[0]).sum();Z=vt[rk:].T # div w_perp=0 at the wall
    w1=np.concatenate([f,0*f]);w2=np.concatenate([0*f,f]);d=np.concatenate([fx,fy]);dx=np.concatenate([fxx,fxy]);dy=np.concatenate([fxy,fyy])
    M=lambda p,q:(p*W)@q.T
    K=np.kron(np.eye(2),M(fx,fx)+M(fy,fy)+k*k*M(f,f))+(M(dx,dx)+M(dy,dy)+k*k*M(d,d))/k/k
    Px,Py=-4*X/a,-4*Y/b;g=w1*Px+w2*Py;S=-M(g,d)/k # -int (w.grad P) w_z^* with w_z=i d/k, w complex: Hermitian part of  i*S type
    H=(1j*S);H=(H+H.conj().T)/2;K=Z.T@K@Z;H=Z.T@H@Z;L=np.linalg.cholesky(K);A=np.linalg.solve(L,np.linalg.solve(L,H).conj().T);return np.linalg.eigvalsh((A+A.conj().T)/2)[-1]
def best(a,b,N):
    ks=np.linspace(.3,2.5,12)/sqrt(a*b);v=[theta(a,b,k,N) for k in ks];i=int(np.argmax(v));lo,hi=ks[max(i-1,0)],ks[min(i+1,11)]
    for _ in range(30):
        m1,m2=lo+(hi-lo)*.382,lo+(hi-lo)*.618
        if theta(a,b,m1,N)>theta(a,b,m2,N): hi=m2
        else: lo=m1
    return theta(a,b,(lo+hi)/2,N),(lo+hi)/2
if __name__=='__main__':
    for N in(8,10,12): q,k=best(1.,1.,N);print('circle',N,'Re = U_mean D/nu =',2/q,'k',k,flush=True)
    for N in(8,10,12,14): q,k=best(.002,.0015,N);print('ellipse',N,'Theta',q,'k',k,flush=True)
    # ---- Theorem H.48
    Th=max(theta(.002,.0015,k,14) for k in np.linspace(.995,1.005,3)*266.2146);j=2.404825557695773;l0=2.25*j*j;l1=2.25*3.37561065269362**2;kk=sqrt(l0*l1)
    mu,rho,a,b,R,sig,B=.00089,997.,.002,.0015,.12,.1,1.;S6=(gamma(3)/gamma(1.5))**(1/3)/sqrt(3*pi)
    def ev(N):
        G=(1/3600/N)/(pi*a*b);Jm,JM=1-a/R,1+a/R;q=JM/Jm;f=JM+a/2/R;hh=a*a/4/R/R/Jm;L=(a*a/2/R/R/b+.75*a*a/R**3)/Jm**2;c0=sqrt(a*b)/j;c1=a/3.8317059;V=2*pi**2*R*a*b;l=(JM*JM-1)/2+a*a/8/R/R
        e=Jm**-.5*(JM+a/2/R+1.5*c0/R)*(JM+c0/R*(1+a/2/R)+a/2/R+c0/R/sqrt(2))
        th=rho*G/mu*(e*e*(Th+a/R*2*a*a/b/kk)+q*(4*a*a/b*a/2/R/l0+a*c1*c1/R/R/Jm+L*c0*c0))
        K0=4*(1/a/a+1/b/b);D1=4/b/R/Jm+((a*a/b/b-1)/R**2+(a*a-b*b)/2/b/R**3)/Jm**3;cq=c0*sqrt(q)
        Lm=sqrt(mu)*G*sqrt(V)*(6/R+L+cq*(D1*f+K0*a/R*(2/Jm+.5)+3/R*(4/b+(a*a-b*b)/(a*b*R*Jm))));LJ=sig*B*B/sqrt(mu)*G*(2*f+hh)*sqrt(V)*cq
        Nn=rho*G*G/sqrt(mu)*sqrt(V)*cq*(6.16*l/b+4*a/R/R+2*f*L+4*f*hh/b+4*hh/R+hh*L);nb=sqrt(mu*K0*V)*G;W=(Lm+LJ+Nn)/(1-th) if th<1 else inf
        C4=cq**.5*S6**1.5;return dict(eps=e-1,theta=th,dist=W/nb,uniq=th+rho*C4*W/mu**1.5)
    print('Theta',Th)
    for N in(64,2000,2500,3000,4000,5000,8000,10371,20000,40000,68668): print(N,{k:round(v,4) for k,v in ev(N).items()})
    for key,lim in(('theta',1.),('uniq',1.)):
        lo,hi=64,10**6
        while hi-lo>1: m=(lo+hi)//2;lo,hi=(lo,m) if ev(m)[key]<lim else (m,hi)
        print('least channels',key,hi,'feed of 64 tubes L/h',64000/hi)
