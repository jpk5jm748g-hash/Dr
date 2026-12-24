from sdp import *
I3=np.eye(2);i6=[(a,b) for a in range(4) for b in range(a,4)]
BS=np.zeros((10,4,4))
for q,(a,b) in enumerate(i6):BS[q,a,b]=BS[q,b,a]=1
def build(d,box,P,scx):
    """matrix data on a cell. z=(x,v,1); forms w_r=lo:(q-rho a)/s, hi:(rho b-q)/s with q_j=1^T(Hmid x_j+c v_j)"""
    N=d['N'];n=2*N;A,O=net(d);A0=np.kron(A-np.eye(N),I3);B=np.kron(O-A,I3);mid=[.5*(a+b) for a,b in box];act=[j for j in range(N) if box[j][1]-box[j][0]>1e-6]
    Hm=[H(d,j,mid[j]) for j in range(N)]
    for j in range(N):A0[:,2*j:2*j+2]+=B[:,2*j:2*j+2]@Hm[j]
    PA=P@A0;PB=P@B;k=len(act);m=n+2*k+1;C0=np.zeros((m,m));C0[:n,:n]=-(PA+PA.T);sc=[];ell=[]
    for q,j in enumerate(act):
        c=max(np.linalg.norm(H(d,j,s)-Hm[j],2) for s in np.linspace(*box[j],7))*1.0;sc.append(c)
        C0[:n,n+2*q:n+2*q+2]=-c*PB[:,2*j:2*j+2];C0[n+2*q:n+2*q+2,:n]=C0[:n,n+2*q:n+2*q+2].T
        l=np.zeros(m);l[2*j:2*j+2]=Hm[j].sum(0);l[n+2*q:n+2*q+2]=c;a,b=d['L'][j]-box[j][1],d['L'][j]-box[j][0]
        lo=l.copy();lo[-1]=-d['rho']*a/scx;hi=-l;hi[-1]=d['rho']*b/scx;ell+=[lo,hi]
    return act,mid,sc,C0,ell,n,k,m
def cell(d,box,P,ng=7,eps=2e-6,scx=1.):
    act,mid,sc,C0,ell,n,k,m=build(d,box,P,scx)
    away=max([max(d['L'][j]-box[j][1],box[j][0]-d['L'][j]) for j in act]+[0])>1e-9
    if k==0:
        t=-np.linalg.eigvalsh(C0[:n,:n])[0];return t,[],[],[],act
    pairs=[];
    if not away: # forms whose constant term vanishes: sign conditions of the stages that touch L
        Z=[r for r in range(2*k) if abs(ell[r][-1])<1e-9]
        for r in Z:ell[r][-1]=0.
        pairs=[(r,s) for u,r in enumerate(Z) for s in Z[u+1:] if r//2!=s//2]
    if away:
        for r in range(2*k):
            for s in range(r+1,2*k):pairs.append((r,s))
    # drop pairs with negative constant term useless? keep those giving (const<=0 allowed)
    T=np.array([.5*(np.outer(ell[r],ell[s])+np.outer(ell[s],ell[r])) for r,s in pairs]) if pairs else np.zeros((0,m,m))
    if away:
        keep=np.ones(len(pairs),bool);T=T[keep]
    if not away:C0=C0[:-1,:-1];T=T[:,:-1,:-1];m-=1
    D=[[ (H(d,j,s)-H(d,j,mid[j]))/sc[q] for s in np.linspace(*box[j],ng)] for q,j in enumerate(act)]
    ix=[np.r_[2*j:2*j+2,n+2*q:n+2*q+2] for q,j in enumerate(act)]
    Gb=[np.array([np.einsum('ai,qab,bj->qij',np.vstack([I3,x]),BS,np.vstack([I3,x])) for x in D[q]]) for q in range(k)]
    np_=len(T);nv=10*k+np_+1
    Fm=np.zeros((nv,m,m))
    for q in range(k):Fm[np.ix_(range(10*q,10*q+10),ix[q],ix[q])]=-BS
    Fm[10*k:10*k+np_]=-T;Fm[-1]=np.eye(m)
    if away:Fm[-1][-1,-1]=1.
    x=np.zeros(nv)
    for q in range(k):
        for a in range(2):x[10*q+i6.index((a,a))]=2e-3;x[10*q+i6.index((a+2,a+2))]=-1e-3
    x[10*k:10*k+np_]=1e-5
    M1=lambda x:C0+np.tensordot(x,Fm,1)
    x[-1]=max(1e-3,-1.5*np.linalg.eigvalsh(M1(x))[0]+1e-4)
    def val(x,mu):
        if np_ and x[10*k:10*k+np_].min()<=0:return np.inf
        try:
            f=x[-1]/mu-2*np.log(np.diag(np.linalg.cholesky(M1(x)))).sum()
            for q in range(k):f-=2*np.log(np.diagonal(np.linalg.cholesky(np.tensordot(x[10*q:10*q+10],Gb[q],(0,1))),axis1=1,axis2=2)).sum()-0+2*sum(np.log(np.diag(np.linalg.cholesky(30.0*np.eye(4)+sg*np.tensordot(x[10*q:10*q+10],BS,1)))).sum() for sg in (1,-1))
            return f-np.log(x[10*k:10*k+np_]).sum()
        except np.linalg.LinAlgError:return np.inf
    mu=abs(x[-1])/5;nb=m+2*ng*k+8*k+np_
    while True:
        for it in range(20):
            Li=np.linalg.inv(np.linalg.cholesky(M1(x)));W=Li@Fm@Li.T;g=-np.trace(W,axis1=1,axis2=2);g[-1]+=1/mu;W=W.reshape(nv,-1);Hs=W@W.T
            for q in range(k):
                s=slice(10*q,10*q+10);F=Gb[q];S=np.einsum('q,gqij->gij',x[s],F);L2=np.linalg.inv(np.linalg.cholesky(S));V=np.einsum('gai,gqij,gbj->gqab',L2,F,L2,optimize=True);g[s]-=np.einsum('gqaa->q',V);V=V.transpose(1,0,2,3).reshape(10,-1);Hs[s,s]+=V@V.T
                for sg in (1,-1):
                    L3=np.linalg.inv(np.linalg.cholesky(30.0*np.eye(4)+sg*np.tensordot(x[s],BS,1)));T3=sg*(L3@BS@L3.T);g[s]-=np.trace(T3,axis1=1,axis2=2);T3=T3.reshape(10,-1);Hs[s,s]+=T3@T3.T
            if np_:
                s=np.arange(10*k,10*k+np_);g[s]-=1/x[s];Hs[s,s]+=1/x[s]**2
            dg=np.sqrt(np.diag(Hs));Hn=Hs/dg[:,None]/dg;Hn[np.diag_indices(nv)]+=1e-12;dx=-np.linalg.solve(Hn,g/dg)/dg;dec=-g@dx;a=1.;f0=val(x,mu)
            while a>1e-9 and not val(x+a*dx,mu)<f0-1e-4*a*dec+1e-9*abs(f0):a/=2
            x=x+a*dx
            if x[-1]<-eps or dec<.5:break
        if x[-1]<-eps or x[-1]-mu*nb*1.2>0 or mu*nb<3e-8:break
        mu/=9
    return x[-1],[np.tensordot(x[10*q:10*q+10],BS,1) for q in range(k)],pairs,x[10*k:10*k+np_],act
def bb(d,P,box,LIM,shard=(0,1),verbose=1,depth0=0):
    t0=time.time();st=[[list(b) for b in box]];done=[];n=0;PB=P@np.kron(net(d)[1]-net(d)[0],I3)
    def split(c):
        w=[np.linalg.norm(PB[:,2*j:2*j+2]@(H(d,j,c[j][1])-H(d,j,c[j][0])),2) for j in range(d['N'])];j=int(np.argmax(w));L=d['L'][j];m=.5*sum(c[j])
        if c[j][0]+1e-3<L<c[j][1]-1e-3:m=L
        a=[list(b) for b in c];b=[list(q) for q in c];a[j][1]=m;b[j][0]=m;return a,b
    while st:
        c=st.pop();n+=1;t,Pi,pr,tau,act=cell(d,c,P)
        if t<0:done.append((c,t,Pi,pr,tau,act))
        else:st+=split(c)
        if verbose and n%40==0:print(n,'open',len(st),'done',len(done),'frac',round(sum(np.prod([(q[1]-q[0])/(b[1]-b[0]) for q,b in zip(c,box) if b[1]-b[0]>1e-6]) for c,*_ in done),4),round(time.time()-t0),flush=True)
        if time.time()-t0>LIM:return None
    print('CELLS',len(done),'max t',max(x[1] for x in done),round(time.time()-t0),flush=True);return done
if __name__=='__main__':
    import pickle;i=int(sys.argv[1]);d=DS[i];P=np.load(sys.argv[2])['P'];r=bb(d,P,d['box'],float(sys.argv[3]))
    if r:pickle.dump((i,P,r),open(f'cert{i}.pkl','wb'))
