from bb2 import build,H,net,DS,BS,i6,I3
import numpy as np,time
KB=30.;I6=np.eye(4);IA=np.array([a for a,b in i6]);IB=np.array([b for a,b in i6]);IC=np.where(IA==IB,.5,1.)
def scale(d,box):
    return float(max(1e-6,d['rho']*np.sqrt(sum(max(abs(a-L),abs(b-L))**2 for (a,b),L in zip(box,d['L'])))))
def chol(M):
    try:return np.linalg.cholesky(M)
    except np.linalg.LinAlgError:return None
def cell(d,box,P,ng=7,eps=2e-6,scx=1.,c0V=None):
    scx=scale(d,box);act,mid,sc,C0,ell,n,k,m=build(d,box,P,scx)
    if k==0:return -np.linalg.eigvalsh(C0[:n,:n])[0],[],[],[],act,0.
    away=c0V is not None or max([max(d['L'][j]-box[j][1],box[j][0]-d['L'][j]) for j in act]+[0])>1e-9
    if away:pairs=[(r,s) for r in range(2*k) for s in range(r+1,2*k)]
    else:
        Z=[r for r in range(2*k) if abs(ell[r][-1])<1e-9]
        for r in Z:ell[r][-1]=0.
        pairs=[(r,s) for u,r in enumerate(Z) for s in Z[u+1:] if r//2!=s//2]
    E=np.array(ell);fw=np.repeat([min(1e4,scx/(d['rho']*(box[j][1]-box[j][0]))) for j in act],2);E=E*fw[:,None]
    if not away:C0=C0[:-1,:-1];E=E[:,:-1];m-=1
    ix=np.array([np.r_[2*j:2*j+2,n+2*q:n+2*q+2] for q,j in enumerate(act)])
    T=np.array([[np.vstack([I3,(H(d,j,s)-H(d,j,mid[j]))/sc[q]]) for s in np.linspace(*box[j],ng)] for q,j in enumerate(act)]) # k,ng,6,3
    Fg=np.einsum('kgai,qab,kgbj->kgqij',T,BS,T,optimize=True)
    pr=np.array(pairs,int).reshape(-1,2);np_=len(pr);dv=int(c0V is not None);nl=10*k+np_;nv=nl+dv+1;M_=m+2*k
    U=np.concatenate([ix[:,IA].ravel(),m+pr[:,0]]);V=np.concatenate([ix[:,IB].ravel(),m+pr[:,1]]);c=np.concatenate([np.tile(IC,k),np.full(np_,.5)]);cc=2*c[:,None]*c
    if dv:
        if not away:   # the constant row is needed again
            raise RuntimeError
        FV=np.zeros((m,m));FV[:n,:n]=P;FV[-1,-1]=-c0V/scx**2
    Uv=np.vstack([np.eye(m),E]) # rows = vectors
    def parts(x):
        pi=np.tensordot(x[:10*k].reshape(k,10),BS,1);M=C0.copy();M[ix[:,:,None],ix[:,None,:]]-=pi
        if np_:
            t=np.zeros((2*k,2*k));t[pr[:,0],pr[:,1]]=.5*x[10*k:nl];M-=E.T@(t+t.T)@E
        if dv:M-=x[nl]*FV
        M[np.diag_indices(m)]+=x[-1];S=np.einsum('kq,kgqij->kgij',x[:10*k].reshape(k,10),Fg);return M,S,pi
    def val(x,mu):
        tau=x[10*k:-1]
        if len(tau) and tau.min()<=0:return np.inf
        M,S,pi=parts(x);f=x[-1]/mu-(np.log(tau).sum() if len(tau) else 0)
        for A in (M,S,KB*I6+pi,KB*I6-pi):
            L=chol(A)
            if L is None:return np.inf
            f-=2*np.log(np.diagonal(L,axis1=-2,axis2=-1)).sum()
        return f
    x=np.zeros(nv);x0=np.zeros(10);
    for a in range(2):x0[i6.index((a,a))]=2e-3;x0[i6.index((a+2,a+2))]=-1e-3
    x[:10*k]=np.tile(x0,k);x[10*k:-1]=1e-4;M,_,_=parts(x);x[-1]=max(1e-3,-1.5*np.linalg.eigvalsh(M)[0]+1e-4)
    mu=abs(x[-1])/5;nb=m+2*ng*k+8*k+np_
    while True:
        for it in range(25):
            M,S,pi=parts(x);Mi=np.linalg.inv(M);G=Uv@Mi@Uv.T;W=Uv@Mi;G2=W@W.T;g=np.zeros(nv);Hs=np.zeros((nv,nv))
            g[:nl]=2*c*G[U,V];g[-1]=1/mu-np.trace(Mi);Hs[:nl,:nl]=cc*(G[U[:,None],U]*G[V[:,None],V]+G[U[:,None],V]*G[V[:,None],U]);h=-2*c*G2[U,V];Hs[-1,:nl]=h;Hs[:nl,-1]=h;Hs[-1,-1]=(Mi*Mi).sum()
            if dv:
                MF=Mi@FV;g[nl]=np.trace(MF);GF=W@FV@W.T;h=2*c*GF[U,V];Hs[nl,:nl]=h;Hs[:nl,nl]=h;Hs[nl,nl]=(MF*MF.T).sum();Hs[nl,-1]=Hs[-1,nl]=-(MF*Mi).sum()
            Li=np.linalg.inv(np.linalg.cholesky(S));A=np.einsum('kgai,kgqij,kgbj->kqgab',Li,Fg,Li,optimize=True);tr=-np.einsum('kqgaa->kq',A);A=A.reshape(k,10,-1);Hq=A@A.transpose(0,2,1)
            for sg in(1,-1):
                L3=np.linalg.inv(np.linalg.cholesky(KB*I6+sg*pi));B=sg*np.einsum('kai,qij,kbj->kqab',L3,BS,L3,optimize=True);tr-=np.einsum('kqaa->kq',B);B=B.reshape(k,10,-1);Hq+=B@B.transpose(0,2,1)
            g[:10*k]+=tr.ravel()
            for q in range(k):Hs[10*q:10*q+10,10*q:10*q+10]+=Hq[q]
            if np_+dv:
                s=np.arange(10*k,nv-1);g[s]-=1/x[s];Hs[s,s]+=1/x[s]**2
            dg=np.sqrt(np.diag(Hs));Hn=Hs/dg[:,None]/dg;Hn[np.diag_indices(nv)]+=1e-12;dx=-np.linalg.solve(Hn,g/dg)/dg;dec=-g@dx;a=1.;f0=val(x,mu)
            while a>1e-9 and not val(x+a*dx,mu)<f0-1e-4*a*dec+1e-9*abs(f0):a/=2
            x=x+a*dx
            if x[-1]<-eps or dec<.5:break
        if x[-1]<-eps or x[-1]-mu*nb*1.2>0 or mu*nb<3e-8:break
        mu/=8
    return x[-1],[p for p in parts(x)[2]],[tuple(int(v) for v in p) for p in pr],x[10*k:nl]*fw[pr[:,0]]*fw[pr[:,1]],act,(float(x[nl]) if dv else 0.)
if __name__=='__main__':
    import bb2
    d=DS[174];P=np.load('R174.npz')['P'];L=d['L'];c=[list(b) for b in d['box']]
    of=[(-.008,.024),(0,.061),(0,.167),(-.129,0),(-.251,-.168),(-.397,-.265),(-.409,-.273),(-.377,.001)]
    for j,o in enumerate(of):c[j]=[max(c[j][0],L[j]+o[0]),min(c[j][1],L[j]+o[1])]
    for f in (bb2.cell,cell):t0=time.time();r=f(d,c,P);print(r[0],time.time()-t0)
    t0=time.time();r=cell(d,d['box'],P);print(r[0],time.time()-t0)
