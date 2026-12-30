"""R_j/r for three devices at arbitrary positions in the propagating-wave interaction model, and a branch and bound over all positions.
R_j/r = 1 + Re(sigma_0 h), h = [S (I-T S)^-1]_{j0,j0}; T_m: partial wave factors of one device with locked generator, sigma_0 = 1+2 T_0.
usage: wavebox.py check | wavebox.py bound <period index> <rel. target> <dmax>"""
import sys,json,time,numpy as np
from scipy.special import hankel1
from scipy.optimize import least_squares
MM=np.array([113809.,24589.]);KK=np.array([947685.,2066974.]);NM=4
def single(path='single.txt',which=-1):
    out=[]
    for r in json.loads([l for l in open(path) if l.startswith('DATA')][which][4:]):
        m=np.arange(-6,7);c=np.array([complex(*z) for z in r['kochin']])*np.array([1j**int(q) for q in m]);mx=abs(c).max()
        s=min((least_squares(lambda x:np.abs(1+2*(x[0]+1j*x[1])*c)-1,[a*np.cos(p)/mx,a*np.sin(p)/mx],xtol=1e-15,ftol=1e-15) for a in(.2,.5,1) for p in np.arange(12)*np.pi/6),key=lambda s:s.cost if np.hypot(*s.x)*mx>1e-2 else 9)
        kap=complex(*s.x);T=(kap*c)[6-NM:7+NM];T=(T+T[::-1])/2
        w=r['w'];A=np.array(r['A']);B=np.array(r['B']);R1=B.sum();z=R1-1j*w*(A.sum()+MM.sum())+1j*KK.sum()/w
        s0=1+2*T[NM];TL=T.copy();TL[NM]-=s0*R1/z;u=abs(1+2*TL)-1
        # project on exact unitarity
        sg=1+2*TL;sg/=abs(sg);TL=(sg-1)/2
        out.append(dict(T=r['T'],k=r['k'],TL=TL,kap=kap,unit=float(abs(u).max()),resid=float(abs(s.fun).max())))
    return out
n=np.arange(-NM,NM+1);DIF=n[:,None]-n[None,:]   # row: receiving order, column: emitting order
def block(k,dx,dy):
    """field H_m e^{i m phi} of the emitter, seen by a receiver displaced by (dx,dy): coefficient of J_n e^{i n phi} is H_{m-n}(kd) e^{i(m-n)a}"""
    d=np.hypot(dx,dy);a=np.arctan2(dy,dx);H=np.stack([hankel1(q,k*d) for q in range(0,2*NM+1)],-1)
    q=-DIF;s=np.where(q<0,(-1.)**np.abs(q),1.);return s*H[...,np.abs(q)]*np.exp(1j*q*a[...,None,None])
def ratio(f,P,full=False):
    """P: (N,3,2); ratio of device 0"""
    k,TL=f['k'],f['TL'];L=2*NM+1;N=len(P);S=np.zeros((N,3*L,3*L),complex)
    for i in range(3):
        for j in range(3):
            if i!=j: S[:,i*L:i*L+L,j*L:j*L+L]=block(k,P[:,i,0]-P[:,j,0],P[:,i,1]-P[:,j,1])
    t=np.tile(TL,3);X=np.linalg.solve(np.eye(3*L)-t[:,None]*S,np.broadcast_to(np.eye(3*L)[:,[NM]],(N,3*L,1)));h=(S@X)[:,NM,0]
    return 1+(h*(1+2*TL[NM])).real
if __name__=='__main__' and sys.argv[1]=='check':
    import re
    F=single();[print(f['T'],'k %.6f'%f['k'],'kappa',np.round(f['kap'],7),'fit',f"{f['resid']:.1e}",'unitarity of locked T0',f"{f['unit']:.1e}",'|T|',abs(f['TL'][NM:]).round(5).tolist()) for f in F]
    dev=[];Rs=None
    for l in open('results.txt'):
        m=re.match(r'LAYOUT R ([\d.]+) N 12 (rim|centre) ([\d ]+?) common.*by T \[([^\]]*)\]',l)
        if not m: continue
        Rs=float(m[1]);a=[float(x) for x in m[3].split()];th=[0,a[0],a[0]+a[1]] if m[2]=='rim' else None
        pos=np.array([[Rs*np.cos(np.radians(t)),Rs*np.sin(np.radians(t))] for t in th]) if th else np.array([[0,0],[Rs,0],[Rs*np.cos(np.radians(a[0])),Rs*np.sin(np.radians(a[0]))]])
        b=np.array([float(x) for x in m[4].split(',')]);q=np.array([max(ratio(f,np.array([pos[[j,(j+1)%3,(j+2)%3]]]))[0] for j in range(3)) for f in F]);dev.append(q-b)
    dev=np.array(dev);print('layouts',len(dev),'model minus BEM: max |.| by period',abs(dev).max(0).round(4).tolist(),'max over',dev.max(0).round(4).tolist(),'max under',dev.min(0).round(4).tolist())
def Habs(k,d,Q):  # |H_q(kd)|, q=0..Q ; decreasing in d
    return np.stack([abs(hankel1(q,k*d)) for q in range(Q+1)],-1)
L_=2*NM+1;AD=np.abs(DIF)
def dblock(k,d,a,psi):
    """derivative of block() for a displacement of the receiver in direction psi"""
    H=np.stack([hankel1(q,k*d) for q in range(0,2*NM+2)],-1)
    def V(q): s=np.where(q<0,(-1.)**np.abs(q),1.);return s*H[...,np.abs(q)]*np.exp(1j*q*a[...,None,None])
    q=-DIF;e=np.exp(1j*psi)[...,None,None];return k/2*(-V(q+1)/e+V(q-1)*e)
def bound(f,B):
    """B: (N,3,2) boxes in d1,d2,theta (d upper end may be inf). returns value at centre and rigorous upper bound over the box (up to rounding)"""
    k,TL=f['k'],f['TL'];N=len(B);far1=np.isinf(B[:,0,1]);far2=np.isinf(B[:,1,1])
    c=B.mean(2);c[far1,0]=B[far1,0,0];c[far2,1]=B[far2,1,0];r=(B[:,:,1]-B[:,:,0])/2;r[far1,0]=0;r[far2,1]=0
    d1,d2,th=c.T;R1,R2,Rt=r.T;d2m=d2+R2
    p1=np.stack([d1,0*d1],1);p2=np.stack([d2*np.cos(th),d2*np.sin(th)],1)
    # pairs (receiver,emitter): displacement of receiver minus emitter
    D={(0,1):-p1,(0,2):-p2,(1,2):p1-p2};arc=2*np.sin(np.minimum(Rt,np.pi)/2)*d2m
    sh={(0,1):R1,(0,2):R2+arc,(1,2):R1+R2+arc};off={(0,1):far1,(0,2):far2,(1,2):far1|far2}
    curv={(0,1):0*R1,(0,2):.5*d2m*Rt**2+R2*Rt,(1,2):.5*d2m*Rt**2+R2*Rt}
    st=np.sqrt(TL.astype(complex));tt=st[:,None]*st[None,:];at=abs(tt)
    S=np.zeros((N,3*L_,3*L_),complex);E=np.zeros((N,3*L_,3*L_));E2=np.zeros_like(E);G=np.zeros((3,N,3*L_,3*L_),complex)
    for (i,j),v in D.items():
        d=np.hypot(*v.T);o=off[i,j];dmin=np.maximum(d-sh[i,j],np.where((i,j)==(1,2),26.,0));
        dmin=np.where(o,{(0,1):d1,(0,2):d2,(1,2):26.+0*d}[i,j],dmin)
        if (i,j)==(1,2):  # one device far, the other near: separation at least difference
            dmin=np.where(far2&~far1,np.maximum(26,d2-(d1+R1)),dmin)
        H=Habs(k,dmin,2*NM+2)
        for (p,q),w in (((i,j),v),((j,i),-v)):
            a=np.arctan2(w[:,1],w[:,0]);sl=(slice(None),slice(p*L_,p*L_+L_),slice(q*L_,q*L_+L_))
            S[sl]=np.where(o[:,None,None],0,block(k,w[:,0],w[:,1])*tt)
            h0=H[:,AD];h1=(H[:,np.abs(DIF+1)]+H[:,np.abs(DIF-1)])/2;h2=(H[:,np.abs(DIF+2)]+2*H[:,AD]+H[:,np.abs(DIF-2)])/4
            s_=sh[i,j][:,None,None]
            E[sl]=np.where(o[:,None,None],h0,np.minimum(k*h1*s_,2*h0))*at
            E2[sl]=np.where(o[:,None,None],0,k*h1*curv[i,j][:,None,None]+.5*k*k*h2*s_**2)*at
            # directions of motion of p1 (d1), p2 (d2), p2 (theta)
            sg=1. if p==max(p,q) else 0.
            for g,(dev,psi) in enumerate(((1,0*th),(2,th),(2,th+np.pi/2))):
                if dev in(p,q):
                    sgn=1. if dev==p else -1.;dd=dblock(k,d,a,psi)*sgn*tt
                    if g==2: dd=dd*d2[:,None,None]
                    G[(g,)+sl]=np.where(o[:,None,None],0,dd)
    I=np.eye(3*L_);A=I-S;e=np.broadcast_to(I[:,[NM]],(N,3*L_,1))
    XR=np.linalg.solve(A,e)[...,0];XL=np.linalg.solve(np.swapaxes(A,1,2),e)[...,0];sT=(1+2*TL[NM])/TL[NM]
    val=1+(sT*(XR[:,NM]-1)).real
    lin=sum(abs((sT*np.einsum('ni,nij,nj->n',XL,G[g],XR)).real)*rr for g,rr in enumerate((R1,R2,Rt)))
    aR,aL=abs(XR),abs(XL);qd=np.einsum('ni,nij,nj->n',aL,E2,aR)
    fz=(far1|far2);qd=np.where(fz,np.einsum('ni,nij,nj->n',aL,np.where((E2==0)&(S==0),E,E2),aR),qd)
    aS=abs(S);nS=np.sqrt(aS.sum(1).max(1)*aS.sum(2).max(1));nE=np.sqrt(E.sum(1).max(1)*E.sum(2).max(1));den=1-nS-nE
    u=np.einsum('nij,nj->ni',E,aR);l=np.einsum('nji,nj->ni',E,aL)
    sec=np.where(den>0,np.linalg.norm(u,axis=1)*np.linalg.norm(l,axis=1)/np.where(den>0,den,1),np.inf)
    return val,val+lin+abs(sT)*(qd+sec)+1e-9
def run(f,target,D=400.,cap=6e7,chunk=20000,t0=None):
    t0=time.time();e=np.linspace(26,D,48);ed=list(zip(e[:-1],e[1:]))+[(D,np.inf)];th=np.linspace(0,np.pi,25);Q=[]
    for i,a in enumerate(ed):
        for b in ed[i:]:
            for q in range(24): Q.append((a,b,(th[q],th[q+1])))
    st=[np.array(Q,float)];n=0;best=0;arg=None;w=0;left=0
    while st:
        B=st.pop()
        if len(B)>chunk: st.append(B[chunk:]);B=B[:chunk]
        c1,c2=B[:,0],B[:,1];fin=np.isfinite(c2[:,1])&np.isfinite(c1[:,1])
        # largest possible separation of 1 and 2
        with np.errstate(invalid='ignore'): 
            mx=np.sqrt(np.maximum.reduce([x**2+y**2-2*x*y*np.cos(B[:,2,1]) for x in(c1[:,0],c1[:,1]) for y in(c2[:,0],c2[:,1])]))
        B=B[~(fin&(mx<26))];B=B[~(B[:,0,0]>=B[:,1,1])] if len(B) else B
        if not len(B): continue
        v,u=bound(f,B);n+=len(B)
        c=B.mean(2);ok=np.isfinite(c).all(1);d12=np.sqrt(c[:,0]**2+c[:,1]**2-2*c[:,0]*c[:,1]*np.cos(c[:,2]));vv=np.where(ok&(d12>=26),v,0)
        if vv.max()>best: best=vv.max();arg=c[vv.argmax()].tolist()
        keep=~(u<=target);w=max(w,u[~keep].max() if (~keep).any() else 0);K=B[keep]
        if len(K):
            if n>cap or best>target: left=len(K)+sum(map(len,st));break
            c=K.mean(2);sz=np.stack([K[:,0,1]-K[:,0,0],K[:,1,1]-K[:,1,0],(K[:,2,1]-K[:,2,0])*np.where(np.isfinite(K[:,1,1]),K[:,1].mean(1),K[:,1,0])],1);sz[~np.isfinite(sz)]=0
            ax=sz.argmax(1);r=np.arange(len(K));m=K[r,ax].mean(1);K1=K.copy();K2=K.copy();K1[r,ax,1]=m;K2[r,ax,0]=m;st.append(np.concatenate([K1,K2]))
    return dict(T=f['T'],target=target,proved=left==0,boxes=n,best=float(best),at=arg,upper=float(w),left=left,sec=round(time.time()-t0,1))
if __name__=='__main__' and sys.argv[1]=='bound':
    f=single()[int(sys.argv[2])];print(run(f,float(sys.argv[3]),float(sys.argv[4])),flush=True)
if __name__=='__main__' and sys.argv[1]=='test':
    rng=np.random.default_rng(0)
    for f in single():
        bad=0;gap=[]
        for s in(.05,.5,3.):
            lo=np.stack([rng.uniform(26,90,300),rng.uniform(26,90,300),rng.uniform(0.3,3,300)],1);B=np.stack([lo,lo+np.array([s,s,s/60])],2);v,u=bound(f,B)
            for _ in range(20):
                x=lo+rng.random((300,3))*np.array([s,s,s/60]);d12=np.sqrt(x[:,0]**2+x[:,1]**2-2*x[:,0]*x[:,1]*np.cos(x[:,2]));P=np.zeros((300,3,2));P[:,1,0]=x[:,0];P[:,2]=np.stack([x[:,1]*np.cos(x[:,2]),x[:,1]*np.sin(x[:,2])],1)
                q=ratio(f,P);bad+=((q>u+1e-9)&(d12>=26)).sum()
            gap.append(np.median(u-v))
        print(f['T'],'violations',bad,'median gap',np.round(gap,5))
if __name__=='__main__' and sys.argv[1]=='auto':
    f=single()[int(sys.argv[2])];gap=float(sys.argv[3]);rng=np.random.default_rng(3);b=(0,None)
    def ev(x):
        P=np.zeros((len(x),3,2));P[:,1,0]=x[:,0];P[:,2]=np.stack([x[:,1]*np.cos(x[:,2]),x[:,1]*np.sin(x[:,2])],1);d=np.hypot(*(P[:,1]-P[:,2]).T);return np.where((d>=26)&(x[:,:2]>=26).all(1),ratio(f,P),0)
    for s in range(12): x=np.stack([26+rng.random(20000)**2*120,26+rng.random(20000)**2*120,rng.random(20000)*np.pi],1);q=ev(x);i=q.argmax();b=max(b,(q[i],x[i]),key=lambda z:z[0])
    for s in range(60): x=b[1]+rng.normal(size=(2000,3))*np.array([3,3,.1])*.85**s;x[0]=b[1];x[:,:2]=np.maximum(x[:,:2],26);x[:,2]=np.clip(x[:,2],0,np.pi);q=ev(x);i=q.argmax();b=max(b,(q[i],x[i]),key=lambda z:z[0])
    print('SEARCH',f['T'],'max %.6f'%b[0],np.round(b[1],4).tolist(),flush=True);print('BOUND',json.dumps(run(f,round(b[0]+gap,4),cap=4e8)),flush=True)
