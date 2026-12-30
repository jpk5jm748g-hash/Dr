"""30-GHz scattering of the complete M9 cell (plasma + two silica windows + alumina ring).
Body of revolution, one order m at a time; edge elements of degree p for the scattered field, tensor mesh, complex-coordinate layer (PML).
E_m = ((d_r w + r a_r)/(im), w/r, (d_z w + r a_z)/(im)),  lengths in units of 1/k.   Time factor exp(-i w t)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, math, sys, json, time
from numpy.polynomial import legendre as Lg
from scipy.special import jv
from scipy.interpolate import CubicSpline
K0=2*math.pi*30e9/299792458*1e-3   # 1/mm
d=np.load('m9.npz'); r0=np.concatenate([[-d['r'][0]],d['r'],[.03]])*1e3; n0=np.concatenate([[d['n'][0]],d['n'],[0]]); cs=CubicSpline(r0,n0); nuw=float(d['nup'])
EPS_W=3.80*(1+2e-4j); EPS_R=9.8*(1+1e-4j)
def sub(brk,h):
    e=[brk[0]]
    for a,b,hh in zip(brk[:-1],brk[1:],h): n=max(1,int(math.ceil((b-a)/hh-1e-9))); e+=list(a+(b-a)*np.arange(1,n+1)/n)
    return np.array(e)
class D1:
    def __init__(s,edges,p,nq):
        s.e=np.asarray(edges)*K0; s.p=p; ne=len(s.e)-1; x,w=Lg.leggauss(nq); s.nq=nq; s.ne=ne
        h=np.diff(s.e)/2; s.x=(s.e[:-1,None]+h[:,None]*(x+1)).ravel(); s.w=(h[:,None]*w).ravel()
        s.F,s.dF,s.P=s.tab(x)
    def loc(s,x):
        P=np.array([Lg.legval(x,np.eye(s.p+1)[j]) for j in range(s.p+1)]); f=[(1-x)/2]+[(P[j+1]-P[j-1])/math.sqrt(4*j+2) for j in range(1,s.p)]+[(1+x)/2]; g=[-.5+0*x]+[P[j]*math.sqrt((2*j+1)/2) for j in range(1,s.p)]+[.5+0*x]
        return np.array(f),np.array(g),np.array([P[j]*math.sqrt((2*j+1)/2) for j in range(s.p)])
    def tab(s,x):
        f,g,P=s.loc(x); n=len(x); h=np.diff(s.e)/2; I=[];J=[];V=[];D=[];J2=[];I2=[];W=[]
        for e in range(s.ne):
            for j in range(s.p+1):
                I+=list(range(e*n,(e+1)*n)); J+=[e*s.p+j]*n; V+=list(f[j]); D+=list(g[j]/h[e])
            for j in range(s.p): I2+=list(range(e*n,(e+1)*n)); J2+=[e*s.p+j]*n; W+=list(P[j]/h[e])
        S=(s.ne*n,s.ne*s.p+1); return sp.csr_matrix((V,(I,J)),S),sp.csr_matrix((D,(I,J)),S),sp.csr_matrix((W,(I2,J2)),(s.ne*n,s.ne*s.p))
class Cell:
    def __init__(s,p=6,plasma=True,win=True,ring=True,h=1.,pml=(7.,12.,6.,12.),sig=5.,model=False):
        s.R1=62+pml[0]; R2=s.R1+pml[1]; s.Z1=10.13+pml[2]; Z2=s.Z1+pml[3]; s.model=model
        re=sub([0,25,30,48,62,s.R1,R2],[5*h,2.5*h,3*h,2.8*h,4*h,4*h]); 
        zz=sub([0,5,10.13,s.Z1,Z2],[2.5*h,2.6*h,3.2*h,4*h]); ze=np.concatenate([-zz[::-1],zz[1:]])
        s.r=D1(re,p,p+4); s.z=D1(ze,p,p+4); r,z=s.r.x/K0,s.z.x/K0
        t=np.clip((r-s.R1)/pml[1],0,1); s.hr=1+1j*sig*t**2; s.rt=s.r.x+1j*sig*K0*pml[1]*t**3/3
        t=np.clip((abs(z)-s.Z1)/pml[3],0,1); s.hz=1+1j*sig*t**2
        s.pc=[]
        if plasma:
            if model: s.pc.append((np.where(r<25,-.5*(r/25)**2/(1+.03j),0),(abs(z)<5)*1.))
            else: s.pc.append((np.where(r<30,-(np.pi/2)*np.maximum(cs(np.minimum(r,30)),0)/(1+1j*nuw),0),np.where(abs(z)<5,np.cos(np.pi*z/10),0)))
        if win: s.pc.append(((r<48)*(EPS_W-1),((abs(z)>5)&(abs(z)<10.13))*1.))
        if ring: s.pc.append((((r>30)&(r<62))*(EPS_R-1),(abs(z)<5)*1.))
        s.rq,s.zq=r,z
    def inc(s,m,sn):
        x=sn*s.r.x; cz=np.exp(1j*math.sqrt(1-sn*sn)*s.z.x); a=1j**(m-1)*jv(m-1,x); b=1j**(m+1)*jv(m+1,x)
        return np.outer((a-b)/2j,cz),np.outer((a+b)/2,cz)
    def inc3(s,m,sn):   # sn = sin(theta) of a plane wave, or ('beam',w_mm): y-polarized Gaussian-spectrum beam with waist at z=0, order m=1
        if not isinstance(sn,tuple): return s.inc(m,sn)+(0.,)
        w=sn[1]*K0; x,g=Lg.leggauss(120); t=.499*np.pi*(x+1)/2; g=g*.499*np.pi/2; q=np.sin(t); kz=np.cos(t); a=np.exp(-q*q*w*w/4)*q*kz*g; a=a/a.sum()
        e=np.exp(1j*np.outer(kz,s.z.x)); psi=(jv(0,np.outer(s.r.x,q))*a)@e; c=(jv(1,np.outer(s.r.x,q))*(a*q/(1j*kz)))@e
        return psi/2j,psi/2,c/2j
    def solve(s,m,sn):
        r=s.r.x; wr=s.r.w; wz=s.z.w; rt,hr,hz=s.rt,s.hr,s.hz; F,dF,P=s.r.F,s.r.dF,s.r.P; f,df,q=s.z.F,s.z.dF,s.z.P; dg=sp.diags
        G=lambda A,w,B:(A.T@dg(w)@B).tocsr(); fr,fp,fz=s.inc3(m,sn)
        pieces=[(1.,1.)]+s.pc
        if m==0:   # azimuthal field only: w = r v
            A=dg(r)@F; dA=F+dg(r)@dF; M=sp.kron(G(A,wr*hr/rt,A),G(df,wz/hz,df))+sp.kron(G(dA,wr/(hr*rt),dA),G(f,wz*hz,f))
            for R,Z in pieces: M=M-sp.kron(G(A,wr*R*hr/rt,A),G(f,wz*Z*hz,f))
            b=sum((((F.T@dg(wr*R*r))@fp)@dg(wz*Z)@f) for R,Z in s.pc); b=np.asarray(b)
            nr,nz=F.shape[1],f.shape[1]; k=np.zeros((nr,nz),bool); k[1:-1,1:-1]=1; k=k.ravel(); x=np.zeros(nr*nz,complex); x[k]=sla.spsolve(M.tocsc()[k][:,k],b.ravel()[k]); v=x.reshape(nr,nz)
            s.n=k.sum(); e=np.zeros((3,len(r),len(wz)),complex); e[1]=(F@v)@f.T; return e
        mu=1/m**2; rF=dg(r)@F; drF=F+dg(r)@dF; rP=dg(r)@P
        kr=sp.kron
        Waa=kr(G(P,wr*r*r/(rt*hr),P),G(f,wz*hz,f))+mu*kr(G(rP,wr*rt/hr,rP),G(df,wz/hz,df))
        Wzz=kr(G(F,wr*r*r*hr/rt,F),G(q,wz/hz,q))+mu*kr(G(drF,wr*rt/hr,drF),G(q,wz/hz,q))
        Waz=-mu*kr(G(rP,wr*rt/hr,drF),G(df,wz/hz,q)); Www=0;Wwa=0;Wwz=0
        for R,Z in pieces:
            t1=wr*R*rt/hr; t2=wz*Z*hz; t3=wr*R*hr*rt; t4=wz*Z/hz
            Www=Www-mu*kr(G(dF,t1,dF),G(f,t2,f))-kr(G(F,wr*R*hr/rt,F),G(f,t2,f))-mu*kr(G(F,t3,F),G(df,t4,df))
            Wwa=Wwa-mu*kr(G(dF,t1,rP),G(f,t2,f)); Wwz=Wwz-mu*kr(G(F,t3,rF),G(df,t4,q)); Waa=Waa-mu*kr(G(rP,t1,rP),G(f,t2,f)); Wzz=Wzz-mu*kr(G(rF,t3,rF),G(q,t4,q))
        M=sp.bmat([[Www,Wwa,Wwz],[Wwa.T,Waa,Waz],[Wwz.T,Waz.T,Wzz]],format='csc')
        c=1/(-1j*m); L=lambda A,X,B:(A.T@X)@B
        bw=0;ba=0;bz=np.zeros((F.shape[1],q.shape[1]),complex)
        for R,Z in s.pc:
            X=(wr*R*r)[:,None]*(wz*Z)[None,:]; bw=bw+c*np.asarray(L(dF,X*fr,f))+np.asarray(L(F,X*fp/r[:,None],f)); ba=ba+c*np.asarray(L(rP,X*fr,f))
            if isinstance(sn,tuple): bw=bw+c*np.asarray(L(F,X*fz,df)); bz=bz+c*np.asarray(L(rF,X*fz,q))
        nr,nz,nq,nzq=F.shape[1],f.shape[1],P.shape[1],q.shape[1]
        k1=np.zeros((nr,nz),bool);k1[1:-1,1:-1]=1;k2=np.zeros((nq,nz),bool);k2[:,1:-1]=1;k3=np.zeros((nr,nzq),bool);k3[:-1]=1
        k=np.concatenate([k1.ravel(),k2.ravel(),k3.ravel()]); b=np.concatenate([bw.ravel(),ba.ravel(),bz.ravel()])
        A=M[k][:,k]; s.n=k.sum(); lu=sla.splu(A,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=.01,options=dict(SymmetricMode=True)); y=lu.solve(b[k]); y+=lu.solve(b[k]-A@y); s.res=np.linalg.norm(A@y-b[k])/np.linalg.norm(b[k])
        x=np.zeros(len(b),complex); x[k]=y; w=x[:nr*nz].reshape(nr,nz); a=x[nr*nz:nr*nz+nq*nz].reshape(nq,nz); az=x[nr*nz+nq*nz:].reshape(nr,nzq)
        return np.array([((dF@w)@f.T+(rP@a)@f.T)/(1j*m),((F@w)@f.T)/r[:,None],((F@w)@df.T+(rF@az)@q.T)/(1j*m)])
    def power(s,m,sn,e,th=(200,)):
        fr,fp,fz=s.inc3(m,sn); E=np.array([e[0]+fr,e[1]+fp,e[2]+fz]); W=2*np.pi*np.outer(s.r.w*s.r.x,s.z.w); X=sum(np.outer(R,Z) for R,Z in s.pc)
        P=X*E; ext=np.sum(W*(P[0]*fr.conj()+P[1]*fp.conj()+P[2]*np.conj(fz))).imag; ab=np.sum(W*X.imag*(abs(E)**2).sum(0))
        plab=np.sum((W*np.outer(*s.pc[0]).imag*(abs(E)**2).sum(0))[:, :])
        ct,wt=Lg.leggauss(th[0]); st=np.sqrt(1-ct**2); u=(P*W/(2*np.pi)); keep=np.abs(X).sum(1)>0; rr=s.r.x[keep]; pp=u[0]+1j*u[1]; pm=u[0]-1j*u[1]
        ph=np.exp(-1j*np.outer(s.z.x,ct)); g=lambda A:A[keep]@ph   # (r,theta)
        J=lambda n:jv(n,np.outer(rr,st))
        Ip=2*np.pi*(-1j)**(m+1)*np.sum(J(m+1)*g(pp),0); Im=2*np.pi*(-1j)**(m-1)*np.sum(J(m-1)*g(pm),0); Iz=2*np.pi*(-1j)**m*np.sum(J(m)*g(u[2]),0)
        # Px+iPy -> order m+1, Px-iPy -> order m-1, seen in the spherical frame at phi: P_rho=(Ip+Im)/2, P_phi=(Ip-Im)/(2i)
        Pr=(Ip+Im)/2; Pf=(Ip-Im)/(2j); Ft=ct*Pr-st*Iz; sca=np.sum(wt*(abs(Ft)**2+abs(Pf)**2))*2*np.pi/(4*np.pi)**2
        u=(1/K0)**2*1e-2; return np.array([ext,ab,sca,plab])*u,E   # cm^2
def run(kw,sn,ms,verbose=True):
    c=Cell(**kw); tot=np.zeros(4); out={}
    for m in ms:
        t=time.time(); e=c.solve(m,sn); q,E=c.power(m,sn,e); tot+=q*(1 if m==0 else 2); out[m]=E
        if verbose: print('  m',m,'n',c.n,'ext %.4f abs %.4f sca %.4f'%tuple(q[:3]),'%.0fs'%(time.time()-t),flush=True)
    print(kw,'sin',sn,'EXT %.4f ABS %.4f SCA %.4f plasma-abs %.4f  balance %.2e'%(*tot,(tot[1]+tot[2])/tot[0]-1),flush=True); return c,out,tot
if __name__=='__main__':
    run(dict(p=6,win=False,ring=False,model=True),0.,[1]); run(dict(p=6,win=False,ring=False),0.,[1]); run(dict(p=5),0.,[1]); run(dict(p=6),0.,[1])
