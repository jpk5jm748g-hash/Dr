import json,numpy as np,sys,time
from scipy.linalg import cho_factor,cho_solve
DS={d['index']:d for d in json.load(open('designs.json'))}
def H(d,j,s):
    t=np.array(d['t'][j]);z=np.array(d['z'][j]);L=d['L'][j];r=d['rho']
    h=r*t*s**3/(1+r*t*s**3);B=z*(s*s+s*L+L*L)/(L**3*(1+r*t*s**3));b=B/(1+B.sum());return (np.diag(h)-np.outer(b,h))*SV/SV[:,None]
SV=np.array([1.,1.,.125])  # x=diag(SV) x'  (exact powers of two)
def net(d):
    N,ne=d['N'],d['ne'];A=np.zeros((N,N));O=np.zeros((N,N))
    for j in range(N):
        a=j+1 if j not in(ne-1,N-1) else None;o=j-1 if j not in(0,ne) else (N-1 if j==0 else ne-1)
        if a is not None:A[a,j]=1
        O[o,j]=1
    return A,O
def sample(d,n=4000,seed=0):
    N=d['N'];A,O=net(d);I3=np.eye(3);A0=np.kron(A-np.eye(N),I3);B=np.kron(O-A,I3);rg=np.random.default_rng(seed);w=-9
    for k in range(n):
        J=A0.copy()
        for j in range(N):
            a,b=d['box'][j];s=rg.choice([a,b]) if k%2 else a+(b-a)*rg.random();J[:,3*j:3*j+3]+=B[:,3*j:3*j+3]@H(d,j,s)
        w=max(w,np.linalg.eigvals(J).real.max())
    return w
def solve(d,ng=9,verbose=1,box=None,tol=1e-6,Kb=1e3):
    N=d['N'];n=3*N;A,O=net(d);I3=np.eye(3);A0=np.kron(A-np.eye(N),I3);B=np.kron(O-A,I3);box=box or d['box']
    V=[]  # variable basis
    iu=[(a,b) for a in range(n) for b in range(a,n)];i6=[(a,b) for a in range(6) for b in range(a,6)];nv=len(iu)+21*N+1
    m=2*n;C1=np.zeros((nv,m,m));PB=np.zeros((nv,n,n))
    for q,(a,b) in enumerate(iu):
        E=np.zeros((n,n));E[a,b]=E[b,a]=1;PB[q]=E;X=E@A0;Y=E@B;C1[q,:n,:n]=-(X+X.T);C1[q,:n,n:]=-Y;C1[q,n:,:n]=-Y.T
    G=[];o=len(iu)
    for j in range(N):
        ix=np.r_[3*j:3*j+3,n+3*j:n+3*j+3];base=[]
        for q,(a,b) in enumerate(i6):
            E=np.zeros((6,6));E[a,b]=E[b,a]=1;base.append(E);C1[np.ix_([o+21*j+q],ix,ix)]=-E
        base=np.array(base);l,h=box[j];gs=np.linspace(l,h,ng) if h-l>1e-6 else [.5*(l+h)]
        for s in gs:
            T=np.vstack([I3,H(d,j,s)]);G.append((j,np.einsum('ai,qab,bj->qij',T,base,T)))
        G.append((j,base,'b'));G.append((j,-base,'b'))
    C1[-1]=np.eye(m)
    x=np.zeros(nv);
    for q,(a,b) in enumerate(iu):
        if a==b:x[q]=.5
    def cons(x):
        S=[np.tensordot(x,C1,1),np.tensordot(x,PB,1)];S.append(np.eye(n)-S[1]);R=[]
        for g in G:
            j=g[0];v=np.tensordot(x[o+21*j:o+21*j+21],g[1],1);R.append(v+(Kb*np.eye(6) if len(g)>2 else x[-1]*I3))
        return S,R
    x[-1]=10.;mu=1.;t0=time.time()
    def val(x,mu):
        S,R=cons(x);f=x[-1]/mu
        for M in S+R:
            try:f-=2*np.log(np.diag(np.linalg.cholesky(M))).sum()
            except np.linalg.LinAlgError:return np.inf
        return f
    it=0
    while mu>tol/200:
        for k in range(12):
            S,R=cons(x);g=np.zeros(nv);g[-1]=1/mu;Hs=np.zeros((nv,nv))
            for M,F,sg in((S[0],C1,1),(S[1],PB,1),(S[2],PB,-1)):
                act=slice(None) if F is C1 else slice(0,o);Fi=F[act];Li=np.linalg.inv(np.linalg.cholesky(M));W=Li@Fi@Li.T*sg;Wf=W.reshape(len(W),-1);g[act]-=np.trace(W,axis1=1,axis2=2);Hs[act,act]+=Wf@Wf.T
            for r,M in zip(G,R):
                j=r[0];ix=np.r_[o+21*j:o+21*j+21];F=r[1]
                if len(r)==2:ix=np.r_[ix,nv-1];F=np.concatenate([F,I3[None]])
                Li=np.linalg.inv(np.linalg.cholesky(M));W=Li@F@Li.T;Wf=W.reshape(len(W),-1);g[ix]-=np.trace(W,axis1=1,axis2=2);Hs[np.ix_(ix,ix)]+=Wf@Wf.T
            Hs[np.diag_indices(nv)]*=1+1e-13
            dx=-cho_solve(cho_factor(Hs),g);dec=-g@dx;a=1.;f0=val(x,mu)
            while a>1e-10 and not val(x+a*dx,mu)<f0-1e-4*a*dec+1e-9*abs(f0):a/=2
            x=x+a*dx;it+=1
            if dec<.5:break
        if verbose:print(f'mu {mu:.1e} t {x[-1]:.6g} it {it} {time.time()-t0:.0f}s',flush=True)
        if x[-1]<-tol*50 and mu<abs(x[-1])/300:break
        mu/=6
    P=np.tensordot(x,PB,1);Pi=[sum(c*(np.eye(6)[:,[a]]@np.eye(6)[[b]]+(0 if a==b else np.eye(6)[:,[b]]@np.eye(6)[[a]])) for c,(a,b) in zip(x[o+21*j:],i6)) for j in range(N)]
    return x[-1],P,Pi
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        d=DS[i];print(i,'sampled max Re eig',sample(d),flush=True);t,P,Pi=solve(d);print('RESULT',i,t,flush=True);np.savez(f'c{i}.npz',t=t,P=P,Pi=np.array(Pi))
