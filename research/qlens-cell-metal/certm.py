"""Certified transmission of the M9 cell with windows, ring, seals, coil, flanges and gaskets (metal: tangential E = 0) for a 30-GHz beam whose amplitude rises as exp(gamma t).
k = k0 (1+i s), s = gamma/omega0.  Units 1/k0.  Trial electric AND magnetic field, both tangentially continuous on all of space:
V = theta U + (1-theta) (E_inc + U_ext);  U = Nedelec polynomials (least squares), U_ext = field of finitely many electric and magnetic point dipoles (exact outgoing Maxwell solution).
curl E = ik H + ik q,  curl H = -ik eps E - ik g ;   |T - T_h| <= |k|^2/(s |W|) (|q|^2+|g|^2).   exp(-i w t)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, math, sys, json, time
from numpy.polynomial import legendre as Lg
from scipy.special import jv
try: from numba import njit, prange
except ImportError: njit=None
import cell, metal
K0=cell.K0
def shp(p,x):
    P=np.array([Lg.legval(x,np.eye(p+1)[j]) for j in range(p+1)])
    f=np.array([(1-x)/2,(1+x)/2]+[(P[j+1]-P[j-1])/math.sqrt(4*j+2) for j in range(1,p)]); g=np.array([-.5+0*x,.5+0*x]+[P[j]*math.sqrt((2*j+1)/2) for j in range(1,p)])
    return f,g,np.array([P[j]*math.sqrt((2*j+1)/2) for j in range(p)])
def grade(brk,sing,h,lev,fac=.15):
    out=[]; hs=h if isinstance(h,(list,tuple)) else [h]*(len(brk)-1)
    for a,b,h in zip(brk[:-1],brk[1:],hs):
        L=b-a; pts=[a,b]; la=a in sing; lb=b in sing; d=min(h,L/(2 if la and lb else 1))
        if la: pts+=[a+d*fac**i for i in range(0 if d<L else 1,lev+1)]
        if lb: pts+=[b-d*fac**i for i in range(0 if d<L else 1,lev+1)]
        pts=sorted(set(np.round(pts,9))); q=[pts[0]]
        for u,v in zip(pts[:-1],pts[1:]): n=max(1,int(math.ceil((v-u)/h-1e-6))); q+=list(u+(v-u)*np.arange(1,n+1)/n)
        out+=q[:-1]
    return np.array(out+[brk[-1]])

def _dip(X,S,P,M,k):
    n=X.shape[0]; E=np.zeros((n,3),np.complex128); H=np.zeros((n,3),np.complex128); ik=1j*k
    for i in prange(n):
        e0=e1=e2=h0=h1=h2=0j
        for j in range(S.shape[0]):
            a=X[i,0]-S[j,0]; b=X[i,1]-S[j,1]; c=X[i,2]-S[j,2]; R=math.sqrt(a*a+b*b+c*c); a/=R;b/=R;c/=R; u=1/R
            G=math.exp(-k.imag*R)*(math.cos(k.real*R)+1j*math.sin(k.real*R))*u/(4*math.pi); A=G*(k*k+ik*u-u*u); B=G*(-k*k-3*ik*u+3*u*u); C=ik*G*(ik-u)
            p0,p1,p2=P[j,0],P[j,1],P[j,2]; m0,m1,m2=M[j,0],M[j,1],M[j,2]; d=(a*p0+b*p1+c*p2)*B; f=(a*m0+b*m1+c*m2)*B
            e0+=A*p0+a*d+C*(b*m2-c*m1); e1+=A*p1+b*d+C*(c*m0-a*m2); e2+=A*p2+c*d+C*(a*m1-b*m0)
            h0+=A*m0+a*f-C*(b*p2-c*p1); h1+=A*m1+b*f-C*(c*p0-a*p2); h2+=A*m2+c*f-C*(a*p1-b*p0)
        E[i,0]=e0;E[i,1]=e1;E[i,2]=e2;H[i,0]=h0;H[i,1]=h1;H[i,2]=h2
    return E,H
def _np(X,S,P,M,k):
    E=[];H=[]
    for x in X:
        d=x-S; R=np.sqrt((d*d).sum(1))[:,None]; d=d/R; u=1/R; G=np.exp(1j*k*R)*u/(4*np.pi); A=G*(k*k+1j*k*u-u*u); B=G*(-k*k-3j*k*u+3*u*u); C=1j*k*G*(1j*k-u)
        E.append((A*P+B*d*(d*P).sum(1)[:,None]+C*np.cross(d,M)).sum(0)); H.append((A*M+B*d*(d*M).sum(1)[:,None]-C*np.cross(d,P)).sum(0))
    return np.array(E),np.array(H)
dip=njit(parallel=True,fastmath=True)(_dip) if njit else _np
class Cert:
    def __init__(c,s=1e-3,w=15.,p=8,h=5.,lev=3,plasma=True,cellon=True,nphi=160,hm=2.6,metal=True):
        c.s=s;c.k=1+1j*s;c.w=w*K0;c.p=p;c.plasma=plasma;c.metal=metal;c.cellon=cellon;c.nphi=nphi
        c.R1,c.R2,c.Z1,c.Z2,c.Rs,c.Zs=67.,79.,19.,31.,64.5,17.
        if metal: c.re=grade([0,30,32.69,35.31,40,42,44,48,50,62,c.R1,c.R2],(30,40,42,44,48,50,62),[h,hm,hm,hm,hm,hm,hm,hm,1.5*hm,h,h],lev); c.ze=grade([0,2,3.27,5,10.13,15,c.Z1,c.Z2],(2,5,10.13,15),[hm,hm,hm,hm,1.5*hm,h,h],lev)
        else: c.re=grade([0,30,48,62,c.R1,c.R2],(30,48,62),[h,hm,hm,h,h],lev); c.ze=grade([0,5,10.13,c.Z1,c.Z2],(5,10.13),[hm,hm,h,h],lev)
        c.x,c.g=Lg.leggauss(p+4); c.F,c.D,c.P=shp(p,c.x)
        x,g=Lg.leggauss(140); q=.9999*(x+1)/2; g=g*.9999/2; a=np.exp(-q*q*c.w**2/4)*q*g; c.bq=q; c.ba=a/a.sum(); c.bk=np.sqrt(c.k**2-q*q)
    def eps(c,r,z):  # mm, z>=0 ; chi at the complex frequency
        X=np.zeros(np.broadcast(r,z).shape,complex); r,z=np.broadcast_arrays(r,z); nu=cell.nuw
        if c.plasma: X=X+np.where((r<30)&(z<5),-(np.pi/2)*np.maximum(cell.cs(np.minimum(r,30)),0)*np.cos(np.pi*np.minimum(z,5)/10)/(c.k*(c.k+1j*nu)),0)
        if c.cellon: X=X+np.where((r<48)&(z>5)&(z<10.13),cell.EPS_W-1,0)+np.where((r>30)&(r<62)&(z<5),cell.EPS_R-1,0)
        if c.metal: X=X+np.where((r>32.69)&(r<35.31)&(z>3.27)&(z<5),6.+.3j-cell.EPS_R,0)
        return X
    def pec(c,i,j):
        if not c.metal: return False
        r=(c.re[i]+c.re[i+1])/2; z=(c.ze[j]+c.ze[j+1])/2; return (40<r<44 and z<2) or (50<r<62 and 5<z<15) or (42<r<62 and 10.13<z<15)
    def inc(c,r,z):  # lengths 1/k0, tensor grid ; amplitudes of exp(i phi): E_r,E_phi,E_z,H_r,H_phi,H_z
        j0=jv(0,np.outer(r,c.bq)); j1=jv(1,np.outer(r,c.bq)); e=np.exp(1j*np.outer(c.bk,z)); q,a,K,k=c.bq,c.ba,c.bk,c.k
        psi=(j0*a)@e; cc=(j1*(a*q/(1j*K)))@e; psz=(j0*(a*1j*K))@e; psr=-(j1*(a*q))@e
        jr=(j0-j1/np.outer(r,q))*q; ccr=(jr*(a*q/(1j*K)))@e
        R=r[:,None]; return np.array([psi/2j,psi/2,cc/2j,(cc/2/R-psz/2)/(1j*k),(psz/2j-ccr/2j)/(1j*k),psr/2/(1j*k)])
    def th(c,r,z):
        a=np.clip((r-c.R1)/(c.R2-c.R1),0,1); b=np.clip((z-c.Z1)/(c.Z2-c.Z1),0,1); S=lambda t:1-t*t*(3-2*t); dS=lambda t:-6*t*(1-t)
        return S(a)[:,None]*S(b)[None],(dS(a)/((c.R2-c.R1)*K0))[:,None]*S(b)[None],S(a)[:,None]*(dS(b)/((c.Z2-c.Z1)*K0))[None]
    def geo(c,i,j):
        a,b=c.re[i],c.re[i+1]; u,v=c.ze[j],c.ze[j+1]; rm=a+(b-a)*(c.x+1)/2; zm=u+(v-u)*(c.x+1)/2; hr=(b-a)/2*K0; hz=(v-u)/2*K0
        return rm,zm,rm*K0,zm*K0,hr,hz,np.outer(c.g*hr*rm*K0,c.g*hz)
    def ops(c,i,j):   # value matrices: E(3),curlE(3) as function of (w,ar,az)
        rm,zm,r,z,hr,hz,W=c.geo(i,j); R=r[:,None]; n=len(r)
        F,D,P=c.F,c.D,c.P; T=lambda A,B:np.einsum('ax,bz->xzab',A,B).reshape(n*n,-1); Fr,Dr,Pr=F,D/hr,P/hr; Fz,Dz,Pz=F,D/hz,P/hz; Z=lambda a:np.zeros((n*n,a))
        nw,na=F.shape[0]**2,F.shape[0]*P.shape[0]; rr=np.repeat(r,n)[:,None]
        E=[np.hstack([T(Dr,Fz),rr*T(Pr,Fz),Z(na)])/1j,np.hstack([T(Fr,Fz)/rr,Z(na),Z(na)]),np.hstack([T(Fr,Dz),Z(na),rr*T(Fr,Pz)])/1j]
        C=[np.hstack([Z(nw),Z(na),T(Fr,Pz)]),np.hstack([Z(nw),rr*T(Pr,Dz),-T(Fr,Pz)-rr*T(Dr,Pz)])/1j,np.hstack([Z(nw),-T(Pr,Fz),Z(na)])]
        return E,C
    def dofs(c):
        nr,nz,p=len(c.re)-1,len(c.ze)-1,c.p; g=lambda e:np.concatenate([[e,e+1],[]]).astype(int)
        N1r=nr*p+1; N1z=nz*p+1; I1=lambda e,ne:np.array([e,e+1]+[ne+1+e*(p-1)+t for t in range(p-1)]); I0=lambda e:e*p+np.arange(p)
        NW=N1r*N1z; NA=nr*p*N1z; NZ=N1r*nz*p; c.N=NW+NA+NZ; c.sz=(N1r,N1z,NW,NA,NZ)
        def m(i,j):
            a,b=I1(i,nr),I1(j,nz); return np.concatenate([(a[:,None]*N1z+b).ravel(),(NW+I0(i)[:,None]*N1z+b).ravel(),(NW+NA+a[:,None]*(nz*p)+I0(j)).ravel()])
        return m,nr,nz
    def fixed(c,par):
        N1r,N1z,NW,NA,NZ=c.sz; N=c.N; fx=np.zeros(2*N,bool)
        for o in (0,N): fx[o:o+N1z]=1            # w=0 on the axis
        o=N if par>0 else 0; w=np.arange(N1r)*N1z; a=NW+np.arange(NA//N1z)*N1z; fx[o+w]=1; fx[o+a]=1   # tangential H (even E) or E (odd E) zero at z=0
        m,nr,nz=c.dofs(); free=np.zeros(2*N,bool)
        for i in range(nr):
            for j in range(nz):
                q=m(i,j)
                if c.pec(i,j): fx[q]=1
                else: free[q+N]=1; free[q]=1
        return fx|~free
    def solve(c,ext):
        m,nr,nz=c.dofs(); N=c.N; k=c.k; p=c.p; loc=[]; nint=None; c.sol={}
        fx={s:c.fixed(s) for s in(1,-1)}; cnt=np.zeros(2*N,int); maps={}
        for i in range(nr):
            for j in range(nz): q=m(i,j); q=np.concatenate([q,q+N]); maps[i,j]=q; cnt[q]+=0 if c.pec(i,j) else 1
        bd=set()
        # interior dofs: those owned by one element and not on the outer boundary (boundary ones may be condensed too)
        K={s:([],[],[]) for s in fx}; rhs={s:np.zeros(2*N,complex) for s in fx}; store={}
        for i in range(nr):
            for j in range(nz):
                if c.pec(i,j): continue
                rm,zm,r,z,hr,hz,W=c.geo(i,j); E,C=c.ops(i,j); n=len(r); X=c.eps(rm[:,None],zm[None]).ravel(); sw=np.sqrt(W.ravel())[:,None]; O=np.zeros_like(E[0])
                rows=[np.hstack([C[a]/(1j*k),-E[a]])*sw for a in range(3)]+[np.hstack([-(1+X)[:,None]*E[a],-C[a]/(1j*k)])*sw for a in range(3)]
                Ip,Im=c.inc(r,z),c.inc(r,-z); sh=(rm.max()>c.R1) or (zm.max()>c.Z1)
                if sh:
                    t,tr,tz=c.th(rm,zm); tr=tr.ravel()[:,None]*sw; tz=tz.ravel()[:,None]*sw
                    # grad theta x D : (−tz D_phi, tz D_r − tr D_z, tr D_phi)
                    V=lambda B:[-tz*B[1],tz*B[0]-tr*B[2],tr*B[1]]; Q=V(E); rows+=[np.hstack([q,O]) for q in Q]+[np.hstack([O,q]) for q in Q]
                A=np.vstack(rows); M=A.conj().T@A; q=maps[i,j]
                for s in fx:
                    sg=np.array([1,1,-1]); e=[(Ip[a]+s*sg[a]*Im[a]).ravel()/2 for a in range(3)]; b=[0*e[0]]*6
                    if sh: u=ext[i,j][s]; b=b+[x[:,0] for x in V([v[:,None]/1 for v in u[:3]])]+[x[:,0] for x in V([v[:,None] for v in u[3:]])]; b=[b[a]*sw[:,0] for a in range(6)]+b[6:]
                    else: b=[x*sw[:,0] for x in b]
                    y=A.conj().T@np.concatenate(b); f=fx[s][q]; it=(cnt[q]==1)&~f; ex=(cnt[q]>1)&~f
                    d=1/np.sqrt(np.real(np.diag(M)[it])); Mi=M[np.ix_(it,it)]*d[:,None]*d; ch=np.linalg.cholesky(Mi+1e-15*np.eye(len(d))); Bx=np.linalg.solve(ch,d[:,None]*np.hstack([M[np.ix_(it,ex)],y[it][:,None]]))
                    S=M[np.ix_(ex,ex)]-Bx[:,:-1].conj().T@Bx[:,:-1]; rhs[s][q[ex]]+=y[ex]-Bx[:,:-1].conj().T@Bx[:,-1]
                    g=q[ex]; K[s][0].append(np.repeat(g,len(g))); K[s][1].append(np.tile(g,len(g))); K[s][2].append(S.ravel()); store[s,i,j]=(it,ex,d,np.linalg.solve(ch.conj().T,Bx))
        for s in fx:
            G=sp.csc_matrix((np.concatenate(K[s][2]),(np.concatenate(K[s][0]),np.concatenate(K[s][1]))),(2*N,2*N)); a=(cnt>1)&~fx[s]; G=G[a][:,a]; d=1/np.sqrt(G.diagonal().real); G=sp.diags(d)@G@sp.diags(d); f=d*rhs[s][a]
            lu=sla.splu(G.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True)); y=lu.solve(f)
            for _ in range(3): y+=lu.solve(f-G@y)
            x=np.zeros(2*N,complex); x[a]=d*y
            for i in range(nr):
                for j in range(nz):
                    if c.pec(i,j): continue
                    it,ex,d1,Bx=store[s,i,j]; q=maps[i,j]; x[q[it]]=d1*(Bx[:,-1]-Bx[:,:-1]@x[q[ex]])
            c.sol[s]=x; print('   parity',s,'skeleton',a.sum(),'all',2*N,flush=True)
        c.maps=maps; c.nr,c.nz=nr,nz
    def halves(c,i,j,E,C):  # field and curl values for z>0 and z<0 : arrays [side][6]
        q=c.maps[i,j]; h=len(q)//2; o={}
        for s in (1,-1): x=c.sol[s][q]; o[s]=[A@x[:h] for A in E]+[A@x[h:] for A in E]+[A@x[:h] for A in C]+[A@x[h:] for A in C]
        # parity of (Er,Ep,Ez,Hr,Hp,Hz,curl..) under z->-z for even E : + + - - - +
        g=np.array([1,1,-1,-1,-1,1, -1,-1,1, 1,1,-1]); return [[o[1][a]+o[-1][a] for a in range(12)],[g[a]*(o[1][a]-o[-1][a]) for a in range(12)]]
    def sources(c,at):
        """electric and magnetic dipoles on the closed cylinder r=Rs, |z|=Zs from the scattered field there; any moments give an exact outgoing solution outside"""
        x,g=Lg.leggauss(6); ed=np.linspace(0,c.Rs,27); r=((ed[:-1,None]+(ed[1:]-ed[:-1])[:,None]*(x+1)/2)).ravel()*K0; wr=np.repeat((ed[1:]-ed[:-1])/2,6)*np.tile(g,26)*K0; ez=np.linspace(0,c.Zs,8); z=((ez[:-1,None]+(ez[1:]-ez[:-1])[:,None]*(x+1)/2)).ravel()*K0; wz=np.repeat((ez[1:]-ez[:-1])/2,6)*np.tile(g,7)*K0
        ph=2*np.pi*(np.arange(c.nphi)+.5)/c.nphi; S=[];Q=[];M=[]; Rs=np.array([c.Rs*K0]); f=1j/c.k
        def put(rr,zz,F,n,w):   # F: Er,Ep,Ez,Hr,Hp,Hz amplitudes of exp(i phi); n in (r,z)
            s,co=np.sin(ph)[:,None],np.cos(ph)[:,None]; w=w*2*np.pi/c.nphi; Er,Ep,Ez=2j*F[0]*s,2*F[1]*co,2j*F[2]*s; Hr,Hp,Hz=2*F[3]*co,2j*F[4]*s,2*F[5]*co; nr,nz=n
            nx=lambda a,b,d:(-nz*b,nz*a-nr*d,nr*b)   # n x (a r + b phi + d z)
            P=[f*w*v for v in nx(Hr,Hp,Hz)]; m=[-f*w*v for v in nx(Er,Ep,Ez)]; xyz=lambda v:np.stack([v[0]*co-v[1]*s,v[0]*s+v[1]*co,v[2]],-1).reshape(-1,3)
            S.append(np.stack([rr*co,rr*s,zz+0*co*rr],-1).reshape(-1,3)); Q.append(xyz(P)); M.append(xyz(m))
        for sg in (1,-1):
            F=at(r,np.array([sg*c.Zs*K0]))-c.inc(r,np.array([sg*c.Zs*K0])); put(r,sg*c.Zs*K0,F[:,:,0],(0,sg),wr*r)
            F=at(Rs,sg*z)-c.inc(Rs,sg*z); put(Rs[0]+0*z,sg*z,F[:,0,:],(1,0),wz*Rs[0])
        c.S,c.Q,c.M=np.concatenate(S),np.concatenate(Q),np.concatenate(M); return c.S,c.Q,c.M
    def flux(c):
        """outgoing overlap with the test wave: -ik sum(p.E~inc - m.H~inc)"""
        r=np.hypot(c.S[:,0],c.S[:,1]); s=c.S[:,1]/r; co=c.S[:,0]/r; q,a,K,k=c.bq,c.ba,c.bk,c.k; tot=0j
        for b in range(0,len(r),20000):
            sl=slice(b,b+20000); rr,zz,ss,cc=r[sl],-c.S[sl,2],s[sl],co[sl]; j0=jv(0,np.outer(rr,q)); j1=jv(1,np.outer(rr,q)); e=np.exp(1j*np.outer(zz,K)); 
            Ey=(j0*e)@a; Ez=((j1*e)@(a*q/(1j*K)))*ss; dy=-((j1*e)@(a*q)); Hx=(((j0-j1/np.outer(rr,q))*q*ss[:,None]**2+j1/rr[:,None]*cc[:,None]**2)*e)@(a*q/(1j*K)) - (j0*e)@(a*1j*K); Hy=-(((j0-j1/np.outer(rr,q))*q-j1/rr[:,None])*e)@(a*q/(1j*K))*ss*cc; Hz=dy*cc
            Hx,Hy,Hz=Hx/(1j*k),Hy/(1j*k),Hz/(1j*k)     # forward beam at (r,-z); mirrored: E->(Ex,Ey,-Ez), H->(-Hx,-Hy,Hz)
            P,M=c.Q[sl],c.M[sl]; tot+=np.sum(P[:,1]*Ey-P[:,2]*Ez)-np.sum(-M[:,0]*Hx-M[:,1]*Hy+M[:,2]*Hz)
        return -1j*k*tot
    def at(c,r,z):
        """least-squares fields E and H (total) at a tensor grid (z of one sign)"""
        sg=1 if z[0]>=0 else -1; o=np.zeros((6,len(r),len(z)),complex); g=[1,1,-1,-1,-1,1]; ei=np.clip(np.searchsorted(c.re*K0,r)-1,0,c.nr-1); ej=np.clip(np.searchsorted(c.ze*K0,abs(z))-1,0,c.nz-1); sx,sg0=c.x,c.g; F,D,P=c.F,c.D,c.P
        for i in set(ei):
            for j in set(ej):
                a,b=np.where(ei==i)[0],np.where(ej==j)[0]; h1=(c.re[i+1]-c.re[i])/2*K0; h2=(c.ze[j+1]-c.ze[j])/2*K0; x=(r[a]-c.re[i]*K0)/h1-1; y=(abs(z[b])-c.ze[j]*K0)/h2-1
                Fx,Dx,Px=shp(c.p,x); Fy,Dy,Py=shp(c.p,y); T=lambda A,B:np.einsum('ax,bz->xzab',A,B).reshape(len(a)*len(b),-1); rr=np.repeat(r[a],len(b))[:,None]; Z=lambda n:np.zeros((len(a)*len(b),n)); na=Fx.shape[0]*Px.shape[0]
                E=[np.hstack([T(Dx/h1,Fy),rr*T(Px/h1,Fy),Z(na)])/1j,np.hstack([T(Fx,Fy)/rr,Z(na),Z(na)]),np.hstack([T(Fx,Dy/h2),Z(na),rr*T(Fx,Py/h2)])/1j]
                Q=c.maps[i,j]; h=len(Q)//2
                for k in range(6): q=Q[:h] if k<3 else Q[h:]; o[(k,)+np.ix_(a,b)]=(E[k%3]@((c.sol[1][q]+c.sol[-1][q]) if sg>0 else g[k]*(c.sol[1][q]-c.sol[-1][q]))).reshape(len(a),len(b))
        return o
    def ext(c,field):
        S,Q,M=c.sources(field); print('   dipoles',len(S),flush=True); out={}; key=[];X0=[];X1=[]
        for i in range(len(c.re)-1):
            for j in range(len(c.ze)-1):
                rm,zm,r,z,*_=c.geo(i,j)
                if rm.max()>c.R1 or zm.max()>c.Z1:
                    Rr=np.repeat(r,len(z)); Zz=np.tile(z,len(r)); key.append((i,j,len(Rr)))
                    for sg in (1,-1): X0.append(np.stack([Rr,0*Rr,sg*Zz],1)); X1.append(np.stack([0*Rr,Rr,sg*Zz],1))
        t=time.time(); h0=S[:,1]>0; h1=S[:,0]>0; E0,H0=dip(np.concatenate(X0),S[h0],2*Q[h0],2*M[h0],c.k); E1,H1=dip(np.concatenate(X1),S[h1],2*Q[h1],2*M[h1],c.k)  # mirror pairs contribute equally to the components used; print('   dipole field',len(E0),'points %.0fs'%(time.time()-t),flush=True)
        # phi=0: Ep=Ey (cos), Hr=Hx, Hz ; phi=pi/2: Er=Ey (sin), Ez ; Hp=-Hx (sin)
        o=0
        for i,j,n in key:
            v=[]
            for sg in range(2): a=slice(o,o+n); o+=n; v.append([E1[a,1]/2j,E0[a,1]/2,E1[a,2]/2j,H0[a,0]/2,-H1[a,0]/2j,H0[a,2]/2])
            rm,zm,r,z,*_=c.geo(i,j); I=[c.inc(r,z).reshape(6,-1),c.inc(r,-z).reshape(6,-1)]; v=[[v[q][a]+I[q][a] for a in range(6)] for q in range(2)]
            g=[1,1,-1,-1,-1,1]; out[i,j]={s:[(v[0][a]+s*g[a]*v[1][a])/2 for a in range(6)] for s in(1,-1)}
        return out
    def evaluate(c,ext):
        k=c.k; q2=g2=sh2=rd2=sf=0.; cor=0j; mn=1e9; se=np.array([-4,4,-4]); shm=np.array([4,-4,4]); part={}; g6=[1,1,-1,-1,-1,1]; u0=3e-14
        for i in range(c.nr):
            for j in range(c.nz):
                if c.pec(i,j): continue
                rm,zm,r,z,hr,hz,W=c.geo(i,j); W=W.ravel()*np.pi; E,C=c.ops(i,j); f=c.halves(i,j,E,C); X=c.eps(rm[:,None],zm[None]).ravel(); mn=min(mn,(k*(1+X)).imag.min()/c.s)
                Q=c.maps[i,j]; h=len(Q)//2; ab=[sum(np.abs(M)@(np.abs(c.sol[1][p])+np.abs(c.sol[-1][p])) for M in S) for S in (E,C) for p in (Q[:h],Q[h:])]; rd=u0*(ab[2]+ab[3]+ab[1]+np.abs(1+X)*ab[0]); rd2+=np.sum(8*W*rd**2)
                t,tr,tz=[a.ravel() for a in c.th(rm,zm)]; R=[];V=[]
                for sd in (0,1):
                    U=f[sd]; q=[(U[6+a]/(1j*k)-U[3+a]) for a in range(3)]; g=[-(U[9+a]/(1j*k))-(1+X)*U[a] for a in range(3)]; v=list(U[:6]); dz=tz*(1 if sd==0 else -1)
                    if (i,j) in ext:
                        u=[ext[i,j][1][a]+ext[i,j][-1][a] if sd==0 else g6[a]*(ext[i,j][1][a]-ext[i,j][-1][a]) for a in range(6)]; d=[U[a]-u[a] for a in range(6)]
                        cr=lambda B:[-dz*B[1],dz*B[0]-tr*B[2],tr*B[1]]; x,y=cr(d[:3]),cr(d[3:]); sh2+=sum(np.sum(4*W*(abs(x[a])**2+abs(y[a])**2)) for a in range(3))
                        q=[t*q[a]+x[a]/(1j*k) for a in range(3)]; g=[t*g[a]-y[a]/(1j*k) for a in range(3)]; v=[t*U[a]+(1-t)*u[a] for a in range(6)]
                    dq=sum(np.sum(4*W*abs(q[a])**2) for a in range(3)); dg=sum(np.sum(4*W*abs(g[a])**2) for a in range(3)); q2+=dq; g2+=dg; part[i,j]=part.get((i,j),0)+dq+dg; R.append((q,g)); V.append(v)
                sg=[1,1,-1]
                for sd in (0,1):
                    o=1-sd; Et=[sg[a]*V[o][a] for a in range(3)]; Ht=[-sg[a]*V[o][3+a] for a in range(3)]; cor+=sum(np.sum(W*(shm[a]*R[sd][0][a]*Ht[a]-se[a]*R[sd][1][a]*Et[a])) for a in range(3))
                # tangential H on metal faces
                for di,dj,side in ((1,0,1),(-1,0,-1),(0,1,1),(0,-1,-1)):
                    a,b=i+di,j+dj
                    if 0<=a<c.nr and 0<=b<c.nz and c.pec(a,b):
                        x=c.x; rr=np.array([(c.re[i+1] if side>0 else c.re[i])*K0]) if di else r; zz=z if di else np.array([(c.ze[j+1] if side>0 else c.ze[j])*K0]); eps=1e-9
                        rr=rr-(side*eps if di else 0); zz=zz-(side*eps if dj else 0)
                        for s in (1,-1): F=c.at(rr,s*zz); T=abs(F[4])**2+abs(F[5] if di else F[3])**2; w=(c.g*hz*rr[0]) if di else (c.g*hr*rr); sf+=4*np.pi*np.sum(w*T.ravel())
        x,w=Lg.leggauss(300); r=(x+1)*50*K0; w=w*50*K0; I=c.inc(r,np.array([0.]))[:,:,0]; Et=[I[0],I[1],-I[2]]; Ht=[-I[3],-I[4],I[5]]
        cz=lambda e,h:(-4*e[0]*h[1])-(4*e[1]*h[0]); W0=np.pi*np.sum(w*r*(cz(I[:3],Ht)-cz(Et,I[3:])))
        T0=1+c.flux()/W0; T=T0-1j*k*cor/W0; K=abs(k)/abs(W0); bound=K*abs(k)*(q2+g2)/c.s; big=sorted(part.items(),key=lambda a:-a[1])[:6]; tot=q2+g2
        return dict(T=[T.real,T.imag],T_uncorrected=[T0.real,T0.imag],q2=q2,g2=g2,shell2=sh2,W=abs(W0),bound=bound,round2=rd2,bound_with_rounding=K*abs(k)*(math.sqrt(tot)+math.sqrt(rd2))**2/c.s,metalH2=sf,metal_error_per_Rs=3.42*K*sf,passivity_min=mn,big=[[c.re[a[0]],c.ze[a[1]],b/tot] for a,b in big])
def galerkin(c,p=7,h=1.):
    """start field from the PML code, at the complex frequency"""
    C=metal.Full(p=p,plasma=c.plasma,h=h,hard=c.metal); nu=cell.nuw
    if c.plasma: R,Z=C.pc[0]; C.pc[0]=(R*(1+1j*nu)/(c.k*(c.k+1j*nu)),Z)
    k2=c.k**2; C.pc=[(R*k2,Z) for R,Z in C.pc]; import inspect
    src=inspect.getsource(cell.Cell.solve).replace('pieces=[(1.,1.)]+s.pc','pieces=[(VAC,1.)]+s.pc').replace('s.inc3(m,sn)','INC(s.r.x,s.z.x)[:3]'); assert 'VAC' in src and 'INC' in src
    ns=dict(vars(cell)); ns.update(VAC=k2,INC=c.inc); exec('import types\n'+'\n'.join(l[4:] for l in src.split('\n')),ns); e=ns['solve'](C,1,('beam',0)); print('   galerkin residual',C.res,flush=True); return C,e
def interp(C,e,c):
    from scipy.interpolate import BarycentricInterpolator as BI
    def mat(D,x,der=0):
        M=np.zeros((len(x),len(D.x)))
        for a,xx in enumerate(x):
            el=min(max(np.searchsorted(D.e,xx)-1,0),D.ne-1); sl=slice(el*D.nq,(el+1)*D.nq); b=BI(D.x[sl],np.eye(D.nq)); d=1e-3; M[a,sl]=b(xx) if not der else (8*(b(xx+d)-b(xx-d))-(b(xx+2*d)-b(xx-2*d)))/(12*d)
        return M
    def f(r,z):
        A,B,Ad,Bd=mat(C.r,r),mat(C.z,z).T,mat(C.r,r,1),mat(C.z,z,1).T; v=[A@e[a]@B for a in range(3)]; R=r[:,None]; k=1j*c.k
        H=[(1j*v[2]/R-A@e[1]@Bd)/k,(A@e[0]@Bd-Ad@e[2]@B)/k,(v[1]/R+Ad@e[1]@B-1j*v[0]/R)/k]; return np.array(v+H)+c.inc(r,z)
    return f
def run(kw,iters=1,out=None):
    t=time.time(); c=Cert(**kw); print(kw,'elements',len(c.re)-1,len(c.ze)-1,flush=True); C,e=galerkin(c); f=interp(C,e,c); del C; res=[]
    for it in range(iters):
        x=c.ext(f); c.solve(x); r=c.evaluate(x); r.update(kw=kw,iter=it,sec=time.time()-t); print(json.dumps(r),flush=True); res.append(r); f=c.at
    return c,res
if __name__=='__main__': run(json.loads(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 1)

