"""Explicit current for the exchange psi_k x phi_Xi -> (U(dtau) psi_k) x phi_Xf  (Theorems 35.115 and 35.116).
One particle coordinate x in [0,1] with hard walls, two internal levels k=0,1 with different moments.  Units hbar=M=L=1, time unit M L^2/hbar.
H = p^2/2 + V(x) + s_k x + eps_k + u(t) m_k f(x),  f = 0 for x >= 0.4 (no winding at the destination).
The drive is one real current made of two pulses.  Each pulse is a sum of tones and rotates one vector v_k of every internal level by a full turn
through one auxiliary level r, i.e. it reflects v_k.  The auxiliary level lies outside the used levels.  Two reflections carry phi_Xi -> w_k -> chi_k, where chi_k returns to the target by the free motion.
The Schroedinger equation is solved without averaging.
usage: clock_current.py SEED LEVELS
"""
import sys,json,numpy as np,numba as nb,time
seed0,M=int(sys.argv[1]),int(sys.argv[2])
NB=120;NX=2000;xg=(np.arange(NX)+.5)/NX;S=np.array([np.sqrt(2)*np.sin((n+1)*np.pi*xg) for n in range(NB)]);dx=1/NX
f=np.where(xg<.4,(1-(xg/.4)**2)**3,0.);eps=(0.,5000.3);TB=np.diag((np.arange(1,NB+1)*np.pi)**2/2)
pk=lambda c,s:(lambda g:g/np.sqrt((g*g).sum()*dx))(np.exp(-(xg-c)**2/4/s**2)*np.sin(np.pi*xg)**2)
def build(seed,M_=None):
    """static potential, moments and levels for one design"""
    global V,slope,mom,L,Pi,Pf,ai,af,keep,N,A_,M
    if M_:M=M_
    rng=np.random.default_rng(seed);A_=rng.uniform(-60,60,5);V=sum(a*np.cos((j+1)*np.pi*xg+.7*j) for j,a in enumerate(A_));slope=(0.,float(rng.uniform(10,60)));mom=(1.,float(rng.uniform(.3,.9)));L=[]
    for k in(0,1):
        E,U=np.linalg.eigh(TB+(S*(V+slope[k]*xg))@S.T*dx);U=U[:,:M]*np.sign(U[0,:M]+1e-300);F=S.T@U;L.append((E[:M],mom[k]*(F.T*f)@F*dx,F))
    Pi,Pf=pk(.27,.12),pk(.73,.12);Pf=Pf-float((Pi*Pf).sum()*dx)*Pi;Pf/=np.sqrt((Pf*Pf).sum()*dx)
    ai=[L[k][2].T@Pi*dx for k in(0,1)];af=[L[k][2].T@Pf*dx for k in(0,1)]
    N=int(next(n for n in range(4,M) if all((ai[k][:n]**2).sum()>1-1e-5 and (af[k][:n]**2).sum()>1-1e-5 for k in(0,1))))
def metric(r):
    """second-order level shifts (units of g^2) and smallest distance of a tone from a foreign transition"""
    P=[];sh=0.;dm=1e9
    vs=[np.sqrt(ai[k][:N]**2+af[k][:N]**2)/np.sqrt(2) for k in(0,1)];ws=[np.abs(L[k][0][:N]-L[k][0][r]) for k in(0,1)]
    om=np.concatenate(ws);am=np.concatenate([2*vs[k]/np.abs(L[k][1][:N,r]) for k in(0,1)]);own=[(k,n) for k in(0,1) for n in range(N)]
    for k in(0,1):
        E,l,_=L[k];D_=E[:,None]-E[None,:]
        for t in range(len(om)):
            for sg in(1,-1):
                X_=D_+sg*om[t];res=np.zeros_like(X_,bool)
                if own[t][0]==k:n=own[t][1];res[n,r]=sg>0;res[r,n]=sg<0;res|=np.abs(X_)<1e-9
                cp=(am[t]*np.abs(l)/2)**2;Y=np.where(res,np.inf,X_);sh_=np.abs((cp/Y).sum(1))[:max(N,r+1)].max();sh+=sh_
                w_=np.abs(Y)*(1+1e3*(np.abs(l)*am[t]<.05));dm=min(dm,w_[:r+1].min())
    return sh,dm
@nb.njit(fastmath=True,cache=False)
def prop(psi,E,lamW,Q,am,om,ph,t0,T,ns,rec):
    n=len(E);dt=T/ns;h=np.exp(-1j*E*dt/2);full=h*h;c=psi*h;Qc=Q.astype(np.complex128);rot=np.exp(1j*om*dt);z=np.exp(1j*(om*(t0+dt/2)+ph));out=np.zeros((rec,n),np.complex128);ut=np.zeros(rec);k=0
    for s in range(ns):
        u=0.
        for j in range(len(am)):u+=am[j]*z[j].real
        z=z*rot
        if s%4096==0:z=np.exp(1j*(om*(t0+(s+1.5)*dt)+ph))
        b=Qc.T@c;b=b*np.exp(-1j*lamW*u*dt);c=Qc@b
        if s%(ns//rec)==0 and k<rec:out[k]=c*h;ut[k]=u;k+=1
        c=c*(full if s<ns-1 else h)
    return c,out,ut
def solvew(k,chi,r1,r2):                      # unit vector on the first N levels, orthogonal to a_k and chi_k, aligned with strongly coupled levels
    C=np.array([ai[k][:N].conj(),chi[:N].conj()],complex);_,_,Vh=np.linalg.svd(C);Z=Vh[2:].conj().T
    lw=np.abs(L[k][1][:N,r1])*np.abs(L[k][1][:N,r2]);y=Z.conj().T@(lw*(np.abs(ai[k][:N])+np.abs(chi[:N])+.1));y/=np.linalg.norm(y);w=np.zeros(M,complex);w[:N]=Z@y;return w
def tones(v,r):
    a,o,p=[],[],[]
    for k in(0,1):
        E,l,_=L[k]
        for n in range(M):
            if n==r or abs(v[k][n])<1e-7:continue
            c=np.conj(v[k][n])/l[n,r];a.append(2*abs(c));o.append(E[n]-E[r]);p.append(np.angle(c))
    return np.array(a),np.array(o),np.array(p)
def nonres():                                 # smallest distance of a tone from a foreign transition
    pass
def run(g,r1,r2,dtau,rec=0,scale=1.):
    T1=np.pi/g;T=2*T1;chi=[];V1=[];V2=[]
    for k in(0,1):
        E=L[k][0];c=np.exp(1j*E*T)*af[k]*np.exp(-1j*eps[k]*dtau);w=solvew(k,c,r1,r2)
        if w is None:return None
        v1=ai[k]-w;v2=w-c;v1[N:]=0;v2[N:]=0;V1.append(v1/np.linalg.norm(v1));V2.append(v2/np.linalg.norm(v2));chi.append(c)
    for v,r in((V1,r1),(V2,r2)):
        for k in(0,1):v[k][r]=0;v[k][np.abs(v[k])<1e-9]=0
    res=[];P=[tones(V1,r1),tones(V2,r2)];tr=[]
    for k in(0,1):
        E,l,F=L[k];lw,Q=np.linalg.eigh(l);c=ai[k].astype(complex);ns=int(np.ceil(T1*max(E[-1]-E[0],1)*1.6*scale));rr=[]
        for j,(a,o,p) in enumerate(P):
            c,out,ut=prop(c,E,lw,Q,g*a,o,p,j*T1,T1,ns,max(rec,1));rr.append((out,ut))
        res.append(np.vdot(af[k]*np.exp(-1j*eps[k]*dtau),c));tr.append(rr)
    m=(res[0]+res[1])/2;fid=abs(m)**2;err=max(np.linalg.norm([np.sqrt(max(0,2-2*abs(res[k])*np.cos(np.angle(res[k])-np.angle(m))))]) for k in(0,1))
    return dict(T=T,amp=[[abs(x),float(np.angle(x))] for x in res],fidelity=float(fid),error=float(err),umax=float(g*max(P[0][0].sum(),P[1][0].sum())),tones=[len(P[0][0]),len(P[1][0])]),P,tr
if __name__=='__main__':
    t0=time.time();dtau=-7.3;pool=[]
    for sd in range(seed0*100000,seed0*100000+100000):
        if time.time()-t0>240:break
        build(sd,18)
        if N>8:continue
        for r in range(N,min(M-4,N+3)):
            sh,dm=metric(r)
            if dm>.5:pool.append((float(sh),sd,r,float(dm),N))
    pool.sort();print('POOL',len(pool),json.dumps(pool[:5]),flush=True);best=None
    for sh,sd,r,dm,_ in pool[:14]:
        build(sd,18);q=run(.02,r,r,dtau)[0]
        if best is None or q['error']<best[0]:best=(q['error'],sd,r);print('TRY',sd,r,round(sh,2),json.dumps(q),flush=True)
        if time.time()-t0>420:break
    _,sd,r=best;build(sd,24)
    print('MODEL',json.dumps(dict(seed=sd,r=r,V=A_.tolist(),slope=slope,moment=mom,eps=eps,N=N,M=M,E=[x.tolist() for x in (L[0][0][:r+1],L[1][0][:r+1])],l=[x.tolist() for x in(L[0][1][:N,r],L[1][1][:N,r])])),flush=True)
    for g in(.08,.04,.02,.01,.005,.0025,.00125):
        if time.time()-t0>760:break
        q=run(g,r,r,dtau);print('RUN',json.dumps(dict(g=g,**q[0])),round(time.time()-t0),flush=True);gl=g
    q=run(.02,r,r,dtau,scale=2.);print('HALFSTEP',json.dumps(q[0]),round(time.time()-t0),flush=True)
    build(sd,34);q=run(.02,r,r,dtau);print('MORELEVELS',json.dumps(q[0]),round(time.time()-t0),flush=True);build(sd,24)
    q=run(.005,r,r,dtau,rec=240)
    print('TONES',json.dumps([[[round(float(a)*.005,7),round(float(o),6),round(float(p),6)] for a,o,p in zip(*P)] for P in q[1]]),flush=True)
    X=np.linspace(0,1,61);iX=np.minimum((X*NX).astype(int),NX-1)
    for k in(0,1):
        F=L[k][2]
        for j in(0,1):
            out,ut=q[2][k][j];rho=np.abs(out@F[iX].T)**2
            for z in range(0,240,8):print('RHO',k,j,z,json.dumps([round(float(v),3) for v in rho[z]]))
            if k==0:print('UT',j,json.dumps([round(float(v),4) for v in ut]))
    print('DONE',round(time.time()-t0))
