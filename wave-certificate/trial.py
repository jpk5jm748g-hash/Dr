import numpy as np
from scipy.special import hyp2f1,j0,j1
from numpy.polynomial.legendre import leggauss
g=9.81;h=25.;R0=5.;c0=1.5;a=3.;zc=-8.;rho=1025.
def breaks(): 
    e=[0,.06,.12,.2,.3,.42,.58,.76,.96,1.16,1.36]; return [-np.pi+x for x in e]+[-np.pi/2]+[-x for x in e[::-1]]
def body(n):
    x,w=leggauss(n);P=[]
    b=breaks()
    for l,u in zip(b[:-1],b[1:]):
        t=(l+u)/2+(u-l)/2*x; ww=w*(u-l)/2
        r=R0+c0*np.cos(t);z=c0*np.sin(t);P+=[(rr,zz,np.cos(tt),np.sin(tt),2*np.pi*rr*c0*v,0) for rr,zz,tt,v in zip(r,z,t,ww)]
    x,w=leggauss(3*n)
    P+=[(a*np.sqrt(1-u*u),zc+a*u,np.sqrt(1-u*u),u,2*np.pi*a*a*v,1) for u,v in zip(x,w)]
    return np.array(P)
def qgrid(nu,Q,n):
    k=nu
    for _ in range(200): k=k-(k*np.tanh(k*h)-nu)/(np.tanh(k*h)+k*h/np.cosh(k*h)**2)
    kr,ki=k.real,abs(k.imag); b=[kr]; d=ki
    e=kr
    while e<.5: e=min(e+d,.5);b.append(e);d*=2
    e=kr;d=ki;L=[]
    while e>0: e=max(e-d,0);L.append(e);d*=2
    b=L[::-1]+b
    while b[-1]<Q: b.append(b[-1]+min(.5,b[-1]))
    b=np.array(b);x,w=leggauss(n)
    return ((b[:-1]+b[1:])[:,None]/2+(b[1:]-b[:-1])[:,None]/2*x).ravel(),((b[1:]-b[:-1])[:,None]/2*w).ravel(),k
def ring(r,z,nr,nz,rs,zs):
    d=z-zs;T=r*r+rs*rs+d*d;X=4*r*r*rs*rs/T**2
    F=hyp2f1(.25,.75,1,X);Fp=3/16*hyp2f1(1.25,1.75,2,X)
    G=F/np.sqrt(T); GT=-.5*F/T**1.5-2*X*Fp/T**1.5; GP=GT+4*rs*rs/T**2.5*Fp
    return G/(4*np.pi),(2*r*nr*GP+2*d*nz*GT)/(4*np.pi)
def coef(q,nu):
    if nu is None:
        e=np.exp(-2*q*h);M=1/(1+e); f=np.exp(-q*h); return e*M,-f*M,M
    f=np.exp(-q*h);e=f*f;D=(q-nu)-(q+nu)*e
    return (2*nu+(q+nu)*e)/D,(q+nu)/D*f,(q-nu)/D
def kern(B,src,nu,Q=200,n=20):
    r,z,nr,nz=B[:,0,None],B[:,1,None],B[:,2,None],B[:,3,None];rs,zs=src[:,0],src[:,1]
    G,N=ring(r,z,nr,nz,rs,zs); G2,N2=ring(r,z,nr,nz,rs,-zs); s=-1 if nu is None else 1
    q,w,k=qgrid(nu if nu is not None else .06-.01j,Q,n); A,Bc,C=coef(q,nu)
    J0s=j0(np.outer(q,rs));Ep=np.exp(np.outer(q,zs));Em=np.exp(-np.outer(q,zs+h))
    J=j0(np.outer(r[:,0],q));J1=j1(np.outer(r[:,0],q));ep=np.exp(np.outer(z[:,0],q))
    up=((A*w)[:,None]*Ep+(Bc*w)[:,None]*Em)*J0s; dn=((Bc*w)[:,None]*Ep+(C*w)[:,None]*Em)*J0s
    em=np.exp(-np.outer(z[:,0]+h,q))
    H=(J*ep)@up+(J*em)@dn
    HN=nz*((J*ep*q)@up-(J*em*q)@dn)-nr*((J1*ep*q)@up+(J1*em*q)@dn)
    return G+s*G2+H/(4*np.pi),N+s*N2+HN/(4*np.pi),k
def sources(m=60,d=.3,dw=.06,ms=20,ra=.6,mind=.12):
    # hull rings: depth-clustered near both waterlines
    S=[]
    x=(np.arange(m)+.5)/m; t=-np.pi*(x-.8*np.sin(2*np.pi*x)/(2*np.pi))
    for tt in t:
        s=np.sin(-tt); dd=dw+(d-dw)*min(1,s/.6); 
        rr=R0+(c0-dd)*np.cos(tt); zz=-max((c0-dd)*s,mind); S.append((rr,zz))
    x,_=leggauss(ms); S+=[(ra*a*np.sqrt(1-u*u),zc+ra*a*u) for u in x]
    return np.array(S)
def solve(nu,**k):
    B=body(10);S=sources(**k);G,N,kap=kern(B,S,nu)
    W=np.sqrt(B[:,4]);V=np.stack([B[:,3]*(B[:,5]==b) for b in(0,1)],1)
    A=N*W[:,None];sc=np.linalg.norm(A,axis=0);flux=np.stack([(N*(B[:,4]*(B[:,5]==b))[:,None]).sum(0) for b in(0,1)])
    fv=np.stack([(V*(B[:,4]*(B[:,5]==b))[:,None]).sum(0) for b in(0,1)])
    X=np.linalg.lstsq(np.vstack([A/sc,1e3*flux/sc]),np.vstack([V*W[:,None],1e3*fv]).astype(complex),rcond=1e-12)[0]/sc[:,None]
    return B,S,X,G,N,V,kap
if __name__=='__main__':
    w=2*np.pi/8
    for kw in [dict(),dict(m=90,d=.25,dw=.05,mind=.1),dict(m=90,d=.35,dw=.08,mind=.08),dict(m=60,d=.4,dw=.1,mind=.1)]:
        s=.1*w+1j*w;nu=-s*s/g
        B,S,X,G,N,V,k=solve(nu,**kw); r=N@X-V; L=[.12307692,.36499]
        n2=[[sum((abs(r[B[:,5]==b,j])**2*B[B[:,5]==b,4]).real) for b in(0,1)] for j in(0,1)]
        Nn=[np.sqrt(sum(n2[j][b]/L[b] for b in(0,1))) for j in(0,1)]
        phi=G@X;Z=-rho*s*(V.T@(B[:,4,None]*phi))
        print(kw,'rel',[np.sqrt(sum(n2[j])/(74.02,37.7)[j]) for j in(0,1)],'maxS',abs(X).max(),'err',rho*abs(s)**2/s.real*np.outer(Nn,Nn).round(12)); print(Z)
