"""Certified transmission of the M9 cell (plasma + two silica windows + alumina ring) for a 30-GHz beam whose amplitude rises as exp(gamma t).
k = k0 (1+i s), s = gamma/omega0.  Units 1/k0.  Trial electric AND magnetic field, both tangentially continuous on all of space:
V = theta U + (1-theta) U_ext;  U = Nedelec polynomials (least squares), U_ext = field of finitely many point dipoles (exact outgoing Maxwell solution).
curl E = ik H + ik q,  curl H = -ik eps E - ik g ;   |T - T_h| <= |k|^2/(s |W|) (|q|^2+|g|^2).   exp(-i w t)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, math, sys, json, time
from numpy.polynomial import legendre as Lg
from scipy.special import jv
try: from numba import njit, prange
except ImportError:
    njit=None
import cell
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
def _dip(X,S,P,k):
    n=X.shape[0]; E=np.zeros((n,3),np.complex128); H=np.zeros((n,3),np.complex128)
    for i in prange(n):
        e0=e1=e2=h0=h1=h2=0j
        for j in range(S.shape[0]):
            a=X[i,0]-S[j,0]; b=X[i,1]-S[j,1]; c=X[i,2]-S[j,2]; R=math.sqrt(a*a+b*b+c*c); a/=R;b/=R;c/=R
            G=np.exp(1j*k*R)/(4*math.pi*R); u=1/R; A=G*(k*k+1j*k*u-u*u); B=G*(-k*k-3j*k*u+3*u*u); p0,p1,p2=P[j,0],P[j,1],P[j,2]
            d=(a*p0+b*p1+c*p2)*B; e0+=A*p0+a*d; e1+=A*p1+b*d; e2+=A*p2+c*d
            C=-1j*k*G*(1j*k-u); h0+=C*(b*p2-c*p1); h1+=C*(c*p0-a*p2); h2+=C*(a*p1-b*p0)
        E[i,0]=e0;E[i,1]=e1;E[i,2]=e2;H[i,0]=h0;H[i,1]=h1;H[i,2]=h2
    return E,H
def _np(X,S,P,k):
    E=[];H=[]
    for x in X:
        d=x-S; R=np.sqrt((d*d).sum(1))[:,None]; d=d/R; G=np.exp(1j*k*R)/(4*np.pi*R); u=1/R
        E.append((G*(k*k+1j*k*u-u*u)*P+G*(-k*k-3j*k*u+3*u*u)*d*(d*P).sum(1)[:,None]).sum(0)); H.append((-1j*k*G*(1j*k-u)*np.cross(d,P)).sum(0))
    return np.array(E),np.array(H)
dip=njit(parallel=True,fastmath=True)(_dip) if njit else _np
class Cert:
    def __init__(c,s=1e-3,w=15.,p=8,h=5.,lev=3,plasma=True,cellon=True,nphi=200,hm=2.6):
        c.s=s;c.k=1+1j*s;c.w=w*K0;c.p=p;c.plasma=plasma;c.cellon=cellon;c.nphi=nphi
        c.R1,c.R2,c.Z1,c.Z2=68.,80.,16.,28.
        c.re=grade([0,30,48,62,c.R1,c.R2],(30,48,62),[h,hm,hm,h,h],lev); c.ze=grade([0,5,10.13,c.Z1,c.Z2],(5,10.13),[hm,hm,h,h],lev)
        c.x,c.g=Lg.leggauss(p+4); c.F,c.D,c.P=shp(p,c.x)
        x,g=Lg.leggauss(140); q=.9999*(x+1)/2; g=g*.9999/2; a=np.exp(-q*q*c.w**2/4)*q*g; c.bq=q; c.ba=a/a.sum(); c.bk=np.sqrt(c.k**2-q*q)
    def eps(c,r,z):  # mm, z>=0 ; chi at the complex frequency
        X=np.zeros(np.broadcast(r,z).shape,complex); r,z=np.broadcast_arrays(r,z); nu=cell.nuw
        if c.plasma: X=X+np.where((r<30)&(z<5),-(np.pi/2)*np.maximum(cell.cs(np.minimum(r,30)),0)*np.cos(np.pi*np.minimum(z,5)/10)/(c.k*(c.k+1j*nu)),0)
        if c.cellon: X=X+np.where((r<48)&(z>5)&(z<10.13),cell.EPS_W-1,0)+np.where((r>30)&(r<62)&(z<5),cell.EPS_R-1,0)
        return X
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
        return fx
    def solve(c,ext):
        m,nr,nz=c.dofs(); N=c.N; k=c.k; p=c.p; loc=[]; nint=None; c.sol={}
        fx={s:c.fixed(s) for s in(1,-1)}; cnt=np.zeros(2*N,int); maps={}
        for i in range(nr):
            for j in range(nz): q=m(i,j); q=np.concatenate([q,q+N]); maps[i,j]=q; cnt[q]+=1
        bd=set()
        # interior dofs: those owned by one element and not on the outer boundary (boundary ones may be condensed too)
        K={s:([],[],[]) for s in fx}; rhs={s:np.zeros(2*N,complex) for s in fx}; store={}
        for i in range(nr):
            for j in range(nz):
                rm,zm,r,z,hr,hz,W=c.geo(i,j); E,C=c.ops(i,j); n=len(r); X=c.eps(rm[:,None],zm[None]).ravel(); sw=np.sqrt(W.ravel())[:,None]; O=np.zeros_like(E[0])
                rows=[np.hstack([C[a]/(1j*k),-E[a]])*sw for a in range(3)]+[np.hstack([-(1+X)[:,None]*E[a],-C[a]/(1j*k)])*sw for a in range(3)]
                Ip,Im=c.inc(r,z),c.inc(r,-z); sh=(rm.max()>c.R1) or (zm.max()>c.Z1)
                if sh:
                    t,tr,tz=c.th(rm,zm); tr=tr.ravel()[:,None]*sw; tz=tz.ravel()[:,None]*sw
                    # grad theta x D : (−tz D_phi, tz D_r − tr D_z, tr D_phi)
                    V=lambda B:[-tz*B[1],tz*B[0]-tr*B[2],tr*B[1]]; Q=V(E); rows+=[np.hstack([q,O]) for q in Q]+[np.hstack([O,q]) for q in Q]
                A=np.vstack(rows); M=A.conj().T@A; q=maps[i,j]
                for s in fx:
                    sg=np.array([1,1,-1]); e=[(Ip[a]+s*sg[a]*Im[a]).ravel()/2 for a in range(3)]; b=[0*e[0]]*3+[X*e[a] for a in range(3)]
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
                    it,ex,d1,Bx=store[s,i,j]; q=maps[i,j]; x[q[it]]=d1*(Bx[:,-1]-Bx[:,:-1]@x[q[ex]])
            c.sol[s]=x; print('   parity',s,'skeleton',a.sum(),'all',2*N,flush=True)
        c.maps=maps; c.nr,c.nz=nr,nz
    def halves(c,i,j,E,C):  # field and curl values for z>0 and z<0 : arrays [side][6]
        q=c.maps[i,j]; h=len(q)//2; o={}
        for s in (1,-1): x=c.sol[s][q]; o[s]=[A@x[:h] for A in E]+[A@x[h:] for A in E]+[A@x[:h] for A in C]+[A@x[h:] for A in C]
        # parity of (Er,Ep,Ez,Hr,Hp,Hz,curl..) under z->-z for even E : + + - - - +
        g=np.array([1,1,-1,-1,-1,1, -1,-1,1, 1,1,-1]); return [[o[1][a]+o[-1][a] for a in range(12)],[g[a]*(o[1][a]-o[-1][a]) for a in range(12)]]
    def sources(c,at):
        """dipoles on their own mesh: any positions and moments give an exact outgoing solution"""
        re=grade([0,30,48,62],(30,48,62),2.6,1,.3); ze=grade([0,5,10.13],(5,10.13),2.6,1,.3); x,g=Lg.leggauss(5); S=[];Q=[]; ph=2*np.pi*(np.arange(c.nphi)+.5)/c.nphi
        rm=(re[:-1,None]+(re[1:]-re[:-1])[:,None]*(x+1)/2).ravel(); wr=((re[1:]-re[:-1])[:,None]/2*g).ravel()*K0; zm=(ze[:-1,None]+(ze[1:]-ze[:-1])[:,None]*(x+1)/2).ravel(); wz=((ze[1:]-ze[:-1])[:,None]/2*g).ravel()*K0
        X=c.eps(rm[:,None],zm[None]); W=np.outer(wr*rm*K0,wz)*X*2*np.pi/c.nphi; r=rm*K0; z=zm*K0
        for sgn in (1,-1):
            I=c.inc(r,sgn*z)[:3]; e=at(r,sgn*z); T=[((I[a]+e[a])*W).ravel() for a in range(3)]; keep=np.abs(X).ravel()>0; Rr=np.repeat(r,len(z)); Zz=sgn*np.tile(z,len(r))
            for f in ph:
                er=2j*T[0]*math.sin(f); ep=2*T[1]*math.cos(f); ez=2j*T[2]*math.sin(f)
                S.append(np.stack([Rr*math.cos(f),Rr*math.sin(f),Zz],1)[keep]); Q.append(np.stack([er*math.cos(f)-ep*math.sin(f),er*math.sin(f)+ep*math.cos(f),ez],1)[keep])
        return np.concatenate(S),np.concatenate(Q)
    def at(c,r,z):
        """least-squares field E at a tensor grid (z of one sign)"""
        sg=1 if z[0]>=0 else -1; o=np.zeros((3,len(r),len(z)),complex); g=[1,1,-1]; ei=np.clip(np.searchsorted(c.re*K0,r)-1,0,c.nr-1); ej=np.clip(np.searchsorted(c.ze*K0,abs(z))-1,0,c.nz-1); sx,sg0=c.x,c.g; F,D,P=c.F,c.D,c.P
        for i in set(ei):
            for j in set(ej):
                a,b=np.where(ei==i)[0],np.where(ej==j)[0]; h1=(c.re[i+1]-c.re[i])/2*K0; h2=(c.ze[j+1]-c.ze[j])/2*K0; x=(r[a]-c.re[i]*K0)/h1-1; y=(abs(z[b])-c.ze[j]*K0)/h2-1
                Fx,Dx,Px=shp(c.p,x); Fy,Dy,Py=shp(c.p,y); T=lambda A,B:np.einsum('ax,bz->xzab',A,B).reshape(len(a)*len(b),-1); rr=np.repeat(r[a],len(b))[:,None]; Z=lambda n:np.zeros((len(a)*len(b),n)); na=Fx.shape[0]*Px.shape[0]
                E=[np.hstack([T(Dx/h1,Fy),rr*T(Px/h1,Fy),Z(na)])/1j,np.hstack([T(Fx,Fy)/rr,Z(na),Z(na)]),np.hstack([T(Fx,Dy/h2),Z(na),rr*T(Fx,Py/h2)])/1j]
                q=c.maps[i,j]; q=q[:len(q)//2]
                for k in range(3): o[(k,)+np.ix_(a,b)]=(E[k]@((c.sol[1][q]+c.sol[-1][q]) if sg>0 else g[k]*(c.sol[1][q]-c.sol[-1][q]))).reshape(len(a),len(b))
        return o
    def ext(c,field):
        S,Q=c.sources(field); print('   dipoles',len(S),flush=True); out={}; key=[];X0=[];X1=[]
        for i in range(len(c.re)-1):
            for j in range(len(c.ze)-1):
                rm,zm,r,z,*_=c.geo(i,j)
                if rm.max()>c.R1 or zm.max()>c.Z1:
                    Rr=np.repeat(r,len(z)); Zz=np.tile(z,len(r)); key.append((i,j,len(Rr)))
                    for sg in (1,-1): X0.append(np.stack([Rr,0*Rr,sg*Zz],1)); X1.append(np.stack([0*Rr,Rr,sg*Zz],1))
        t=time.time(); h0=S[:,1]>0; h1=S[:,0]>0; E0,H0=dip(np.concatenate(X0),S[h0],2*Q[h0],c.k); E1,H1=dip(np.concatenate(X1),S[h1],2*Q[h1],c.k)  # mirror pairs contribute equally to the components used; print('   dipole field',len(E0),'points %.0fs'%(time.time()-t),flush=True)
        # phi=0: Ep=Ey (cos), Hr=Hx, Hz ; phi=pi/2: Er=Ey (sin), Ez ; Hp=-Hx (sin)
        o=0
        for i,j,n in key:
            v=[]
            for sg in range(2): a=slice(o,o+n); o+=n; v.append([E1[a,1]/2j,E0[a,1]/2,E1[a,2]/2j,H0[a,0]/2,-H1[a,0]/2j,H0[a,2]/2])
            g=[1,1,-1,-1,-1,1]; out[i,j]={s:[(v[0][a]+s*g[a]*v[1][a])/2 for a in range(6)] for s in(1,-1)}
        return out
    def evaluate(c,ext):
        k=c.k; q2=g2=sh2=0.; At=0j; cor=0j; W0=0j; mn=1e9; sg=np.array([1,1,-1]); se=np.array([-4,4,-4]); shm=np.array([4,-4,4]); part={}
        g6=[1,1,-1,-1,-1,1]
        for i in range(c.nr):
            for j in range(c.nz):
                rm,zm,r,z,hr,hz,W=c.geo(i,j); W=W.ravel()*np.pi; E,C=c.ops(i,j); f=c.halves(i,j,E,C); X=c.eps(rm[:,None],zm[None]).ravel(); mn=min(mn,(k*(1+X)).imag.min()/c.s)
                t,tr,tz=[a.ravel() for a in c.th(rm,zm)]; I=[c.inc(r,z).reshape(6,-1),c.inc(r,-z).reshape(6,-1)]; R=[];V=[]
                for sd in (0,1):
                    U=f[sd]; q=[(U[6+a]/(1j*k)-U[3+a]) for a in range(3)]; g=[-(U[9+a]/(1j*k))-(1+X)*U[a]-X*I[sd][a] for a in range(3)]; v=list(U[:6]); dz=tz*(1 if sd==0 else -1)
                    if (i,j) in ext:
                        u=[ext[i,j][1][a]+ext[i,j][-1][a] if sd==0 else g6[a]*(ext[i,j][1][a]-ext[i,j][-1][a]) for a in range(6)]; d=[U[a]-u[a] for a in range(6)]
                        cr=lambda B:[-dz*B[1],dz*B[0]-tr*B[2],tr*B[1]]; x,y=cr(d[:3]),cr(d[3:]); sh2+=sum(np.sum(4*W*(abs(x[a])**2+abs(y[a])**2)) for a in range(3))
                        q=[t*q[a]+x[a]/(1j*k) for a in range(3)]; g=[t*g[a]-y[a]/(1j*k) for a in range(3)]; v=[t*U[a]+(1-t)*u[a] for a in range(6)]
                    dq=sum(np.sum(4*W*abs(q[a])**2) for a in range(3)); dg=sum(np.sum(4*W*abs(g[a])**2) for a in range(3)); q2+=dq; g2+=dg; part[i,j]=part.get((i,j),0)+dq+dg; R.append((q,g)); V.append(v)
                for sd in (0,1):
                    o=1-sd; Ei=[sg[a]*I[o][a] for a in range(3)]; Es=[sg[a]*V[o][a] for a in range(3)]; Hs=[-sg[a]*V[o][3+a] for a in range(3)]
                    At+=sum(np.sum(W*se[a]*X*(I[sd][a]+V[sd][a])*Ei[a]) for a in range(3)); cor+=sum(np.sum(W*(shm[a]*R[sd][0][a]*Hs[a]-se[a]*R[sd][1][a]*Es[a])) for a in range(3))
        x,w=Lg.leggauss(300); r=(x+1)*50*K0; w=w*50*K0; I=c.inc(r,np.array([0.]))[:,:,0]; Et=[I[0],I[1],-I[2]]; Ht=[-I[3],-I[4],I[5]]
        cz=lambda e,h:(-4*e[0]*h[1])-(4*e[1]*h[0]); W0=np.pi*np.sum(w*r*(cz(I[:3],Ht)-cz(Et,I[3:])))
        T0=1-1j*k*At/W0; T=T0-1j*k*cor/W0; bound=abs(k)**2/(c.s*abs(W0))*(q2+g2)
        big=sorted(part.items(),key=lambda a:-a[1])[:6]; tot=q2+g2
        return dict(T=[T.real,T.imag],T_uncorrected=[T0.real,T0.imag],q2=q2,g2=g2,shell2=sh2,W=abs(W0),bound=bound,passivity_min=mn,big=[[c.re[a[0]],c.ze[a[1]],b/tot] for a,b in big])
def galerkin(c,p=8,h=.9):
    """start field from the existing PML code, at the complex frequency"""
    C=cell.Cell(p=p,plasma=c.plasma,win=c.cellon,ring=c.cellon,h=h); k2=c.k**2; nu=cell.nuw
    if c.plasma: R,Z=C.pc[0]; C.pc[0]=(R*(1+1j*nu)/(c.k*(c.k+1j*nu)),Z)
    pc=C.pc; vac=k2-1; C.pc=[(R*k2,Z) for R,Z in pc]
    # vacuum part of eps*k^2-1 enters the operator only
    import types
    src=__import__('inspect').getsource(cell.Cell.solve).replace('pieces=[(1.,1.)]+s.pc','pieces=[(VAC,1.)]+s.pc').replace('s.inc3(m,sn)','INC(s.r.x,s.z.x)[:3]')
    ns=dict(vars(cell)); ns.update(VAC=k2,INC=c.inc); exec('import types\n'+'\n'.join(l[4:] for l in src.split('\n')),ns)
    e=ns['solve'](C,1,('beam',0)); print('   galerkin residual',C.res,flush=True)
    return C,e
def interp(C,e,c):
    """values of the PML solution at the Gauss points of the certificate mesh: Lagrange interpolation inside each PML element"""
    from scipy.interpolate import BarycentricInterpolator as BI
    def mat(D,x):
        M=np.zeros((len(x),len(D.x)))
        for a,xx in enumerate(x):
            el=min(max(np.searchsorted(D.e,xx)-1,0),D.ne-1); sl=slice(el*D.nq,(el+1)*D.nq); M[a,sl]=BI(D.x[sl],np.eye(D.nq))(xx)
        return M
    return lambda r,z:[mat(C.r,r)@e[a]@mat(C.z,z).T for a in range(3)]
def run(kw,iters=2,out=None):
    t=time.time(); c=Cert(**kw); print(kw,'elements',len(c.re)-1,len(c.ze)-1,flush=True); C,e=galerkin(c); f=interp(C,e,c); res=[]
    for it in range(iters):
        x=c.ext(f); c.solve(x); r=c.evaluate(x); r.update(kw=kw,iter=it,sec=time.time()-t); print(json.dumps(r),flush=True); res.append(r)
        f=c.at
    if out: json.dump(res,open(out,'w'),indent=1)
    return c,res
if __name__=='__main__':
    kw=json.loads(sys.argv[1]); run(kw,int(sys.argv[2]) if len(sys.argv)>2 else 2,sys.argv[3] if len(sys.argv)>3 else None)
