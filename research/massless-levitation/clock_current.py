"""Explicit current for the exchange psi_k x phi_Xi -> (U(dtau) psi_k) x phi_Xf  (Theorems 35.115 and 35.116).
One particle coordinate x in [0,1] with hard walls, two internal levels k=0,1 with different moments.  Units hbar=M=L=1, time unit M L^2/hbar.
H = p^2/2 + V(x) + s_k x + eps_k + u(t) m_k f(x),  f = 0 for x >= 0.4 (no winding at the destination).
The drive is one real current made of two pulses.  Each pulse is a sum of tones and rotates one vector v_k of every internal level by a full turn
through one auxiliary level r, i.e. it reflects v_k.  Two reflections carry phi_Xi -> w_k -> chi_k, where chi_k returns to the target by the free motion.
The Schroedinger equation is solved without averaging.
usage: clock_current.py SEED LEVELS
"""
import sys,json,numpy as np,numba as nb,time
seed,M=int(sys.argv[1]),int(sys.argv[2]);rng=np.random.default_rng(seed)
NB=160;xg=(np.arange(4000)+.5)/4000;S=np.array([np.sqrt(2)*np.sin((n+1)*np.pi*xg) for n in range(NB)]);dx=1/4000
A_=rng.uniform(-60,60,4);V=sum(a*np.cos((j+1)*np.pi*xg+.7*j) for j,a in enumerate(A_));f=np.where(xg<.4,(1-(xg/.4)**2)**3,0.)
slope=(0.,23.7);mom=(1.,.62);eps=(0.,5000.3);phi_k=lambda dt:np.exp(-1j*np.array(eps)*dt)
def lev(k):
    H=np.diag((np.arange(1,NB+1)*np.pi)**2/2)+(S*(V+slope[k]*xg))@S.T*dx;E,U=np.linalg.eigh(H);U=U[:,:M];F=S.T@U
    return E[:M],mom[k]*(F.T*f)@F*dx,F
L=[lev(k) for k in(0,1)]
pk=lambda c,s=.085:(lambda g:g/np.sqrt((g*g).sum()*dx))(np.exp(-(xg-c)**2/4/s**2)*np.sin(np.pi*xg)**2)
Pi,Pf=pk(.25),pk(.75);ov=float((Pi*Pf).sum()*dx);Pf=Pf-ov*Pi;Pf/=np.sqrt((Pf*Pf).sum()*dx)
ai=[L[k][2].T@Pi*dx for k in(0,1)];af=[L[k][2].T@Pf*dx for k in(0,1)]
keep=[float(min((ai[k]**2).sum(),(af[k]**2).sum())) for k in(0,1)]
N=int(next(n for n in range(4,M) if all((ai[k][:n]**2).sum()>1-2e-6 and (af[k][:n]**2).sum()>1-2e-6 for k in(0,1))))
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
def solvew(k,chi,r1,r2):                      # w in the span of the first N+2 levels: w_r1=ai_r1, w_r2=chi_r2, w orthogonal to ai and chi, norm one
    n=N+2;C=np.array([np.eye(n)[r1],np.eye(n)[r2],ai[k][:n].conj(),chi[:n].conj()],complex);d=np.array([ai[k][r1],chi[r2],0,0],complex)
    p=np.linalg.pinv(C)@d;_,_,Vh=np.linalg.svd(C);Z=Vh[4:].conj().T;q=1-np.vdot(p,p).real
    if q<=0:return None
    lw=np.abs(L[k][1][:n,r1])*np.abs(L[k][1][:n,r2]);y=Z.conj().T@(lw*(ai[k][:n]+chi[:n]*1j+.3))
    y=y/np.linalg.norm(y)*np.sqrt(q);w=np.zeros(M,complex);w[:n]=p+Z@y;return w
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
        E=L[k][0];c=np.exp(1j*E*T)*af[k]*np.exp(-1j*eps[k]*dtau);c=c*np.exp(1j*0);w=solvew(k,c,r1,r2)
        if w is None:return None
        v1=ai[k]-w;v2=w-c;V1.append(v1/np.linalg.norm(v1));V2.append(v2/np.linalg.norm(v2));chi.append(c)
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
    t0=time.time();dtau=-7.3
    print('MODEL',json.dumps(dict(seed=seed,V=A_.tolist(),slope=slope,moment=mom,eps=eps,N=N,M=M,captured=keep,overlap=ov,E=[x.tolist() for x in (L[0][0][:N+2],L[1][0][:N+2])])),flush=True)
    # choice of the auxiliary levels: strong coupling to all used levels
    sc=[]
    for r in range(0,min(M-4,N+8)):
        q=[np.sqrt(sum((np.abs(ai[k][n])+np.abs(af[k][n]))**2/L[k][1][n,r]**2 for n in range(N) if n!=r)) for k in(0,1)]
        sc.append((float(max(q)),r))
    sc.sort();cand=[r for _,r in sc[:6]];print('AUX',json.dumps(sc[:6]),flush=True);best=None
    for i,r1 in enumerate(cand):
        for r2 in cand:
            if r2==r1:continue
            q=run(.4,r1,r2,dtau)
            if q and (best is None or q[0]['error']<best[0]):best=(q[0]['error'],r1,r2);print('TRY',r1,r2,json.dumps(q[0]),flush=True)
            if time.time()-t0>300:break
    _,r1,r2=best
    for g in(.4,.2,.1,.05,.025,.0125):
        if time.time()-t0>800:break
        q=run(g,r1,r2,dtau);print('RUN',json.dumps(dict(g=g,r1=r1,r2=r2,**q[0])),round(time.time()-t0),flush=True);last=g
    q=run(.05,r1,r2,dtau,scale=2.);print('HALFSTEP',json.dumps(q[0]),round(time.time()-t0),flush=True)
    q=run(.05,r1,r2,dtau,rec=240)
    print('TONES',json.dumps([[[round(float(a)*.05,7),round(float(o),6),round(float(p),6)] for a,o,p in zip(*P)] for P in q[1]]),flush=True)
    X=np.linspace(0,1,61);iX=np.minimum((X*4000).astype(int),3999)
    for k in(0,1):
        F=L[k][2]
        for j in(0,1):
            out,ut=q[2][k][j];rho=np.abs(out@F[iX].T)**2
            for z in range(0,240,8):print('RHO',k,j,z,json.dumps([round(float(v),3) for v in rho[z]]))
            if k==0:print('UT',j,json.dumps([round(float(v),4) for v in ut]))
    print('DONE',round(time.time()-t0))
