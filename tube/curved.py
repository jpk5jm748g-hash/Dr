"""Steady flow and linearized dynamics in a curved elliptical tube (torus, no twist), bend radius R, ellipse a,b turned by the angle phi against the bend plane.
Section coordinates x,y along the axes of the ellipse, h=1+kap*(x cos phi - y sin phi).  u_perp=U/h with div U + ik u_s=0, exactly solenoidal no-slip polynomials.
modes:  base N phi [Q a b R]        flow, pressure, vortices, other steady flows from many starts, k=0 spectrum
        spec N phi shard nshards [Q a b R]   spectrum for each wave number"""
import numpy as np,sys
from math import *
from numpy.polynomial import legendre,chebyshev as C
import scipy.linalg as sl
mu,rho=.00089,997.
class Tube:
    def __init__(s,N,phi,Q,a,b,R):
        s.N,s.a,s.b,s.R,s.Q=N,a,b,R,Q;s.kap=0. if R==0 else 1/R
        nr,nt=N+8,4*N+24;x,wx=legendre.leggauss(nr);r=(x+1)/2;wr=wx/2*r;t=np.arange(nt)*2*pi/nt;Rr,Tt=np.meshgrid(r,t,indexing='ij');X=(Rr*np.cos(Tt)).ravel();Y=(Rr*np.sin(Tt)).ravel();s.W=(wr[:,None]*np.full(nt,2*pi/nt)).ravel()*a*b
        s.X,s.Y=X,Y;s.n=(cos(phi),-sin(phi));s.h=1+s.kap*(a*X*s.n[0]+b*Y*s.n[1])
        idx=[(i,j) for i in range(N+1) for j in range(N+1-i)]
        def T(z,m=3):
            o=[]
            for q in range(m+1): o.append([C.chebval(z,C.chebder(np.eye(N+1)[i],q)) if i>=q else 0*z for i in range(N+1)])
            return o
        def basis(X,Y):
            A=T(X);B=T(Y);b0=1-X*X-Y*Y;o=[[] for _ in range(6)]
            for i,j in idx:
                g=lambda p,q:A[p][i]*B[q][j]
                G,gx,gy,gxx,gxy,gyy=g(0,0),g(1,0),g(0,1),g(2,0),g(1,1),g(0,2)
                for q,v in zip(o,(b0*G,b0*gx-2*X*G,b0*gy-2*Y*G,b0*gxx-4*X*gx-2*G,b0*gxy-2*X*gy-2*Y*gx,b0*gyy-4*Y*gy-2*G)): q.append(v)
            return [np.array(q) for q in o]
        F=basis(X,Y);G=(F[1]*s.W)@F[1].T/a/a+(F[2]*s.W)@F[2].T/b/b;lam,V=np.linalg.eigh(G);kp=lam>1e-12*lam[-1];Qm=(V[:,kp]/lam[kp]**.5).T
        f,fx,fy,fxx,fxy,fyy=[Qm@q for q in F];s.f=(f,fx/a,fy/b,fxx/a/a,fxy/a/b,fyy/b/b)
        tb=np.arange(4*N+16)*2*pi/(4*N+16);H=basis(np.cos(tb),np.sin(tb))
        dn=(Qm@(H[1]*np.cos(tb)+H[2]*np.sin(tb))).T;_,sv,vt=np.linalg.svd(dn);s.Zp=vt[(sv>1e-9*sv[0]).sum():].T   # stream functions: also normal derivative zero
        Bd=np.concatenate([Qm@H[1]/a,Qm@H[2]/b]).T;_,sv,vt=np.linalg.svd(Bd);s.Z=vt[(sv>1e-9*sv[0]).sum():].T
        s.B0=s.make0()
    def pack(s,U1,U1x,U1y,U2,U2x,U2y,w,wx,wy,k):
        h=s.h;hx,hy=s.kap*s.n[0],s.kap*s.n[1];o={}
        o['u']=(U1/h,U2/h,w);o['x']=(U1x/h-U1*hx/h**2,U2x/h-U2*hx/h**2,wx);o['y']=(U1y/h-U1*hy/h**2,U2y/h-U2*hy/h**2,wy)
        o['s']=((1j*k*U1/h-s.kap*w*s.n[0])/h,(1j*k*U2/h-s.kap*w*s.n[1])/h,(1j*k*w+s.kap*(s.n[0]*U1+s.n[1]*U2)/h)/h) if k else ((-s.kap*w*s.n[0])/h,(-s.kap*w*s.n[1])/h,(s.kap*(s.n[0]*U1+s.n[1]*U2)/h)/h)
        return o
    def make0(s):
        f,fx,fy,fxx,fxy,fyy=s.f;P=[s.Zp.T@q for q in s.f];n1,n2=len(P[0]),len(f);z1,z2=np.zeros((n1,f.shape[1])),np.zeros((n2,f.shape[1]));J=lambda a,b:np.concatenate([a,b])
        s.n1=n1;return s.pack(J(P[2],z2),J(P[4],z2),J(P[5],z2),J(-P[1],z2),J(-P[3],z2),J(-P[4],z2),J(z1,f),J(z1,fx),J(z1,fy),0)
    def makek(s,k):
        f,fx,fy,fxx,fxy,fyy=s.f;Zt=s.Z.T;c=np.concatenate;o=0*f
        d,dx,dy=[Zt@c([p,q]) for p,q in ((fx,fy),(fxx,fxy),(fxy,fyy))]
        return s.pack(Zt@c([f,o]),Zt@c([fx,o]),Zt@c([fy,o]),Zt@c([o,f]),Zt@c([o,fx]),Zt@c([o,fy]),1j/k*d,1j/k*dx,1j/k*dy,k)
    def K(s,B): w=s.W*s.h;return mu*sum((np.conj(q)*w)@q.T for c in 'xys' for q in B[c])
    def M(s,B): w=s.W*s.h;return rho*sum((np.conj(q)*w)@q.T for q in B['u'])
    def field(s,B,c): return {q:tuple(c@z for z in B[q]) for q in B}
    def conv(s,B,V):   # <(w.grad)V+(V.grad)w , z>
        w=s.W*s.h*rho;S=0
        for i in range(3):
            g=B['u'][0]*V['x'][i]+B['u'][1]*V['y'][i]+B['u'][2]*V['s'][i]+V['u'][0]*B['x'][i]+V['u'][1]*B['y'][i]+V['u'][2]*B['s'][i]
            S=S+(np.conj(B['u'][i])*w)@g.T
        return S
    def res(s,V):
        w=s.W*s.h*rho;return sum((s.B0['u'][i]*w)@(V['u'][0]*V['x'][i]+V['u'][1]*V['y'][i]+V['u'][2]*V['s'][i]) for i in range(3))
    def newton(s,c,Q,it=30,tol=1e-11):
        q=s.B0['u'][2]@s.W;K=s.K0;n=len(c)
        for j in range(it):
            V=s.field(s.B0,c);L=K+s.conv(s.B0,V);r=K@c+s.res(V)
            A=np.block([[L,-q[:,None]],[q[None],np.zeros((1,1))]]);
            try: d=np.linalg.solve(A,-np.r_[r,0*Q]+np.r_[np.zeros(n),Q-q@c])
            except np.linalg.LinAlgError: return None
            # unknown pressure gradient G enters linearly: L dc - q G = -r
            c=c+d[:n];e=sqrt(abs(d[:n]@K@d[:n])/max(c@K@c,1e-300));s.G=d[n]
            if not np.isfinite(e) or e>1e6: return None
            if e<tol: return c
        return None
    def start(s): s.K0=s.K(s.B0);return s
    def steady(s):
        c=np.zeros(len(s.K0));r=None
        for lam in np.linspace(.05,1,14):
            c=s.newton(c,lam*s.Q)
            if c is None: raise SystemExit('continuation failed at %g'%lam)
        return c
def rates(L,M):
    w,V=np.linalg.eigh(M);ok=w>1e-13*w[-1];T=V[:,ok]/w[ok]**.5;E=T.conj().T@L@T;return -np.linalg.eigvals(E)
def zero_flux(s,c):
    V=s.field(s.B0,c);L=s.K0+s.conv(s.B0,V);M=s.M(s.B0);q=s.B0['u'][2]@s.W;P=sl.null_space(q[None]);return rates(P.T@L@P,P.T@M@P),P.T@L@P
def vort(s,c):
    P=c[:s.n1]@(s.Zp.T@s.f[0]);nr,nt=s.N+8,4*s.N+24;A=P.reshape(nr,nt);m=np.abs(A).max();e=0
    for i in range(1,nr-1):
        for j in range(nt):
            z=A[i,j];nb=[A[i+p,(j+q)%nt] for p in(-1,0,1) for q in(-1,0,1) if p or q]
            if abs(z)>.02*m and (z>max(nb) or z<min(nb)): e+=1
    return e,m
if __name__=='__main__':
    mode,N,phi=sys.argv[1],int(sys.argv[2]),radians(float(sys.argv[3]));ex=sys.argv[4:]
    if mode=='spec': sh,ns=int(ex[0]),int(ex[1]);ex=ex[2:]
    p=[float(z) for z in ex[:4]];Q,a,b,R=p if p else (1/3600/64,.002,.0015,.12)
    s=Tube(N,phi,Q,a,b,R).start();c=s.steady();q=s.B0['u'][2]@s.W;U=Q/(pi*a*b);Re=rho*U*2*sqrt(a*b)/mu
    print('N',N,'phi',sys.argv[3],'dim0',len(c),'Re',round(Re,2),'dp/ds %.4f'%s.G,'ratio to straight %.5f'%(s.G/(4*mu*U*(1/a**2+1/b**2))),'vortices,psi',vort(s,c),'max u/U %.4f'%((c@s.B0['u'][2]).max()/U),flush=True)
    if mode=='base':
        e,L=zero_flux(s,c);print('k 0 growth %.6f'%e.real.max(),'leading',np.round(e[np.argsort(-e.real)[:4]],4),'det sign',np.linalg.slogdet(L)[0],flush=True)
        rng=np.random.default_rng(0);F=[(c,s.G)];n1=s.n1;lk=np.linalg.cholesky(s.K0)
        for t in range(int(60)):
            z=rng.standard_normal(len(c))*np.exp(-np.arange(len(c))/ (10+20*rng.random()));z=np.linalg.solve(lk.T,z);amp=10**rng.uniform(-1,.8);d=c+z/sqrt(z@s.K0@z)*sqrt(c@s.K0@c)*amp
            o=s.newton(d,Q,it=40)
            if o is None: continue
            if all(sqrt((o-g)@s.K0@(o-g))>1e-5*sqrt(c@s.K0@c) for g,_ in F):
                F.append((o,s.G));e,L=zero_flux(s,o);e=e[np.argsort(-e.real)];print('OTHER steady flow: dp ratio to first %.5f distance %.4f vortices'%(s.G/F[0][1],sqrt((o-c)@s.K0@(o-c)/(c@s.K0@c))),vort(s,o),'leading',np.round(e[:5],4),'unstable',(e.real>1e-6).sum(),'real unstable',((e.real>1e-6)&(abs(e.imag)<1e-8)).sum(),'det sign',np.linalg.slogdet(L)[0],flush=True)
        print('number of steady flows found',len(F),flush=True)
    else:
        V=s.field(s.B0,c);k0=1/(2*(R or .12));ks=np.r_[k0*np.arange(1,17),np.geomspace(18*k0,3/b,22),np.geomspace(2300,27000,8)]
        if len(sys.argv)>10: ks=np.array([float(z) for z in sys.argv[10].split(',')])/a
        for k in ks[sh::ns]:
            B=s.makek(k);L=s.K(B)+s.conv(B,V);e=rates(L,s.M(B));m=e[np.argmax(e.real)]
            Kk=s.K(B);w,E=np.linalg.eigh(Kk);ok=w>1e-13*w[-1];T=E[:,ok]/w[ok]**.5;sv=np.linalg.svd(T.conj().T@L@T,compute_uv=False)[-1]
            print('K %.4f ka %.4f growth %.6f freq %.4f inv %.4f'%(k,k*a,m.real,m.imag,1/sv),flush=True)
