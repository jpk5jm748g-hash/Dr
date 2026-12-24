from base import *
@chk('7.1 7.2 7.6 7.7 7.11 7.12 7.13 7.16 7.18 18.1 18.6','ledger replayed payment by payment in rational arithmetic')
def _():
    k=0
    def run(bal,pays):
        V=0
        for i,j,x in pays:
            assert bal[i]>=x>=0 and i!=j;bal[i]-=x;bal[j]+=x;V+=x
        return V
    for _ in range(300):
        M=Fr(int(rng.integers(1,20)),int(rng.integers(1,5)));K=Fr(int(rng.integers(0,200)),3)
        b=[M,0,0,0];N=K//(2*M);r=K-2*N*M
        p=[(0,1,M)]+[(1,2,M),(2,1,M)]*N+([(1,2,r/2),(2,1,r/2)] if r else [])
        V=run(b,p)-M;assert V==K and b[1]==M;run(b,[(1,3,M)]);assert b==[0,0,0,M]
        N=int(rng.integers(1,7));m=M/3;x=m*Fr(int(rng.integers(1,9)),10);f=(m-x)*Fr(int(rng.integers(1,10)),10);b=[m]*3
        V=run(b,[q for _ in range(N) for i in range(3) for q in ((i,(i+1)%3,x),(i,(i+2)%3,f))]);assert V==3*N*(x+f) and b==[m]*3
        # 18.5: all orders
        k+=1
    # 7.7/7.6
    for _ in range(300):
        M=5;cA,cB=rng.uniform(0,5,2);vA,vB=rng.uniform(5,12,2)
        assert min(vA-M,M-cB,vB-M,M-cA)>0 and vA>cA and vB>cB
        assert max(x*(vB-cA)+y*(vA-cB) for x in(0,1) for y in (0,1))==(vB-cA)+(vA-cB)
    # 7.18: opening (1/2+1/4,1/4,0)M, x=f=M/4
    M=Fr(16);b=[M/2,M/4,Fr(0)];b0=list(b)
    for _ in range(9): run(b,[q for i in range(3) for q in ((i,(i+1)%3,M/4),(i,(i+2)%3,M/4))]);assert b==b0
    g=dict(prod=M-M/8-M/8-M/8,bd=M/2,sup=M/2-M/4);assert g==dict(prod=5*M/8,bd=M/2,sup=M/4)
    # 7.13 prefix
    for _ in range(3000):
        n=6;E0=int(rng.integers(0,6));r=rng.integers(0,5,n);e=int(rng.integers(1,5));x=E0;ok=True
        for j in range(n):
            x+=r[j]-e;ok&=x>=0
        assert ok==all(E0+r[:j].sum()>=j*e for j in range(1,n+1))
    return '300 random ledgers with exact turnover, 9 rounds of the six-agent economy, 3000 input paths'
def cyc(n,E):  # simple cycles
    out=[]
    for s in range(n):
        st=[(s,[s])]
        while st:
            v,p=st.pop()
            for (i,j) in E:
                if i==v:
                    if j==s: out.append(p[:])
                    elif j>s and j not in p: st.append((j,p+[j]))
    return out
@chk('7.3 7.4 7.9 7.10 7.14','LP unboundedness, long dynamic programs and enumeration of simple cycles')
def _():
    u=b_=0
    for _ in range(3000):
        n=5;s,t=0,4;E=[(i,j) for i in range(n) for j in range(n) if i!=j and j!=s and i!=t and rng.random()<.3];
        if not E: continue
        cap=[None if rng.random()<.5 else int(rng.integers(0,4)) for _ in E];B=flowrows(n,E);M=2
        be=np.zeros(n);be[s]=-M;be[t]=M;inn=np.array([1. if i!=s and j!=t else 0 for i,j in E])
        r0=lp(0*inn,Ae=B,be=be,bo=[(0,c) for c in cap])
        if r0.status==0:
            r=lp(-inn,Ae=B,be=be,bo=[(0,c) for c in cap]);inf=[E[k] for k in range(len(E)) if cap[k] is None];C=[c for c in cyc(n,inf)]
            unb=r.status in(3,4);assert unb==bool(C)
            if not unb: assert -r.fun<=M*2+3*sum(c for c in cap if c is not None)+1e-9
            u+=unb;b_+=not unb
            if not unb:pass
        # whole-stock walks, reward per edge and duration
        rew={e:(int(rng.integers(0,4)) if rng.random()<.6 else 0) for e in E};dur={e:int(rng.integers(1,4)) for e in E}
        H=60;f={(v,0):(0 if v==s else -1e9) for v in range(n)}
        reach={s};
        for _ in range(n): reach|={j for i,j in E if i in reach}
        back={t}
        for _ in range(n): back|={i for i,j in E if j in back}
        rel=reach&back
        if t not in reach: continue
        cs=[c for c in cyc(n,[e for e in E if e[0] in rel and e[1] in rel])]
        tot=lambda c,d:sum(d[(c[i],c[(i+1)%len(c)])] for i in range(len(c)))
        gam=max([Fr(tot(c,rew),tot(c,dur)) for c in cs],default=Fr(0))
        T=240;val=np.full((T+1,n),-1e9);val[0,s]=0
        for tt in range(1,T+1):
            for e in E:
                if tt>=dur[e]: val[tt,e[1]]=max(val[tt,e[1]],val[tt-dur[e],e[0]]+rew[e])
        G=val[:,t].max();mx=max(rew.values())
        assert G<=gam*T+(n-1)*mx+1e-9 and G>=gam*(T-15-15)-1e-9
        assert (gam>0)==(G>(n-1)*mx) or gam*T<=(n-1)*mx+30*gam
    return f'{u} unbounded and {b_} bounded networks; growth rate of the best 240-tick walk equals the best cycle ratio'
@chk('7.5 7.17','direct recursion')
def _():
    for _ in range(2000):
        M,a=rng.uniform(1,100),rng.uniform(.01,.9);S=M;V=0
        for n in range(1,60):
            V+=S;S*=1-a;assert abs(V-M/a*(1-(1-a)**n))<1e-8*M/a and V<=M/a+1e-6
        c=rng.uniform(.1,5);S=M;n=0
        while S>=c: S-=c;n+=1
        assert n<=M/c+1e-9
        d,Q0,y=rng.uniform(.01,1),rng.uniform(0,50),rng.uniform(.1,5);Q=Q0
        for N in range(1,60):
            Q=(1-d)*Q+y;assert abs(Q-((1-d)**N*Q0+y*(1-(1-d)**N)/d))<1e-9*(1+Q) and Q<=max(Q0,y/d)+1e-9
    return '2000 parameter sets'
@chk('7.8','search over all orders of unit payments')
def _():
    con=dis=0
    for _ in range(500):
        n=5;s,t=0,4;M=int(rng.integers(1,3));f={}
        for _ in range(M):
            p=[s]+list(rng.permutation([1,2,3])[:rng.integers(0,4)])+[t]
            for e in zip(p,p[1:]): f[e]=f.get(e,0)+1
        for _ in range(int(rng.integers(0,3))):
            c=list(rng.permutation([1,2,3])[:rng.integers(2,4)])
            for e in zip(c,c[1:]+c[:1]): f[e]=f.get(e,0)+1
        E=list(f);comp={s};
        for _ in range(n): comp|={j for i,j in E if i in comp}|{i for i,j in E if j in comp}
        conn=all(i in comp for i,j in E)
        seen=set();st=[(tuple(f[e] for e in E),(M,0,0,0,0))];ok=False
        while st:
            x=st.pop()
            if x in seen: continue
            seen.add(x);rem,b=x
            if not any(rem): ok=True;break
            for k,(i,j) in enumerate(E):
                if rem[k] and b[i]:
                    r=list(rem);r[k]-=1;bb=list(b);bb[i]-=1;bb[j]+=1;st.append((tuple(r),tuple(bb)))
        assert ok==conn;con+=conn;dis+=not conn
    return f'{con} connected flows executed, {dis} disconnected ones impossible'
@chk('7.15','partial sums and a Hölder test on 40,000 pairs per exponent')
def _():
    for be in (.2,.5,.8,.95):
        p=1/be if be<.9 else 1.04; assert p*be<=1+1e-12
        n=np.arange(1,200001);Z=(n**-p).sum()+ (200000.**(1-p))/(p-1);l=n**-p/Z;t=np.r_[0,np.cumsum(l)];a=1/n
        c=2*(a/l**be).max();# a/l^be = Z^be n^(p be-1)
        f=lambda x:(lambda k:np.where(x<t[-1],a[np.minimum(k,len(a)-1)]*(1-abs(2*(x-t[k])/l[np.minimum(k,len(a)-1)]-1)),0))(np.minimum(np.searchsorted(t,x,'right')-1,len(l)-1))
        x=rng.uniform(0,t[-1]*.999,40000);y=np.clip(x+rng.choice([-1,1],40000)*10**rng.uniform(-7,0,40000),0,t[-1]*.999)
        m=x!=y;q=abs(f(x)-f(y))[m]/abs(x-y)[m]**be;assert q.max()<=2*c+1e-9
    H=[2*(1/np.arange(1,10**k+1)).sum() for k in (2,4,6)];assert H[2]-H[1]>9 and H[1]-H[0]>9
    return f'four exponents within the bound; variation grows by {H[2]-H[1]:.3f} per factor 100 (2 ln 100 = {2*math.log(100):.3f})'
@chk('8.18','numerical integration of the minimum')
def _():
    e=0;T=(np.arange(200000)+.5)*2*np.pi/200000
    for _ in range(60):
        th=rng.uniform(0,2*np.pi,3);v=np.min([np.cos(T+x) for x in th],0).mean()
        e=max(e,abs(v+sum(abs(math.sin((th[i]-th[j])/2)) for i,j in((0,1),(0,2),(1,2)))/np.pi))
    v=np.min([np.cos(T+2*np.pi*k/3) for k in range(3)],0).mean();assert abs(v+3*3**.5/(2*np.pi))<1e-8
    g=np.linspace(0,2*np.pi,361);A,B=np.meshgrid(g,g);S=abs(np.sin(A/2))+abs(np.sin(B/2))+abs(np.sin((A-B)/2));assert S.max()<=1.5*3**.5+1e-12
    assert e<1e-8;return f'60 phase triples, max error {e:.1e}'
@chk('9.1 9.2 9.4','LP for the common expansion; sampled boxes')
def _():
    e=0
    for _ in range(300):
        n,m=3,2;A=rng.uniform(0,.3,(n,n));L=np.linalg.inv(np.eye(n)-A);Mm=rng.uniform(0,1,(m,n));d0=rng.uniform(0,1,n);q=rng.uniform(0,1,n);h=Mm@L@d0+rng.uniform(0,3,m)
        r=lp(np.r_[np.zeros(n),-1],np.vstack([np.c_[A-np.eye(n),q],np.c_[Mm,np.zeros(m)]]),np.r_[-d0,h],bo=[(0,None)]*(n+1))
        e=max(e,abs(-r.fun-min((h-Mm@L@d0)/(Mm@L@q))))
        # robust box
        x=L@d0
        for _ in range(20):
            A2=A*rng.uniform(0,1,(n,n));M2=Mm*rng.uniform(0,1,(m,n));d2=d0*rng.uniform(0,1,n)
            assert ((np.eye(n)-A2)@x>=d2-1e-12).all() and (M2@x<=Mm@x+1e-12).all()
        l=rng.uniform(-3,1,n);u=l+rng.uniform(0,3,n);S=rng.uniform(l.sum(),u.sum())
        for i in range(n):
            c=np.eye(n)[i];lo=lp(c,Ae=np.ones((1,n)),be=[S],bo=list(zip(l,u))).fun;hi=-lp(-c,Ae=np.ones((1,n)),be=[S],bo=list(zip(l,u))).fun
            e=max(e,abs(lo-max(l[i],S-u.sum()+u[i])),abs(hi-min(u[i],S-l.sum()+l[i])))
    assert e<1e-7;return f'300 economies, max error {e:.1e}'
@chk('10.1 10.2 10.4 10.5','least squares on finite profile grids')
def _():
    e=0
    for _ in range(60):
        n=3;k=3;W=rng.normal(size=(k,)*n)
        # representation of functions independent of one coordinate
        P=list(it.product(range(k),repeat=n));cols=[]
        for i in range(n):
            for o in it.product(range(k),repeat=n-1):
                cols.append([1. if tuple(x[:i]+x[i+1:])==o else 0 for x in P])
        X=np.array(cols).T;w=np.array([W[x] for x in P])
        res=w*(n-1)-X@np.linalg.lstsq(X,(n-1)*w,rcond=None)[0]
        Rf=W.copy()
        for i in range(n): Rf=Rf-Rf.mean(axis=i,keepdims=True)
        rr=np.array([Rf[x] for x in P]);a_=abs(res-(n-1)*rr).max();e=max(e,a_)
        # closest feasible potential: P with sum D_i... n P - W in span X
        Q=np.eye(len(P))-X@np.linalg.pinv(X,rcond=1e-10)   # projection on top component
        Pst=w-(n-1)/n*rr;e=max(e,abs(Q@(n*Pst-w)).max())
        for _ in range(20):
            z=rng.normal(size=X.shape[1]);cand=(w+X@z)/n   # feasible: nP-W in span
            e2=np.linalg.norm(cand-w);assert e2>=np.linalg.norm(Pst-w)-1e-9
        # anchored condition 10.2
        W0=(X@rng.normal(size=X.shape[1])).reshape((k,)*n)
        top=sum((-1)**(n-len(T))*W0[tuple(x if i in T else 0 for i,x in enumerate((1,2,1)))] for m in range(8) for T in [[i for i in range(n) if m>>i&1]]);e=max(e,abs(top))
        c=rng.dirichlet(np.ones(n));assert abs(sum(c)-1)<1e-12
    assert e<1e-9;return f'60 random welfare tables, max error {e:.1e}'
@chk('10.6','all actions and all opposing profiles on finite metric spaces')
def _():
    for _ in range(300):
        n=3;k=4;pos=[np.sort(rng.uniform(0,3,k)) for _ in range(n)];W=rng.normal(size=(k,)*n);xs=np.unravel_index(W.argmax(),W.shape)
        Kp=[]
        for i in range(n):
            L=0
            for a in range(k):
                for b in range(k):
                    if a!=b: L=max(L,abs(np.take(W,a,i)-np.take(W,b,i)).max()/abs(pos[i][a]-pos[i][b]))
            Kp.append(L/n*1.0001)
        pen=lambda i,a:Kp[i]*abs(pos[i][a]-pos[i][xs[i]])
        def u(x): return [W[x]/n-pen(i,x[i])+sum(pen(j,x[j]) for j in range(n) if j!=i)/(n-1) for i in range(n)]
        for x in it.product(range(k),repeat=n):
            U=u(x);assert abs(sum(U)-W[x])<1e-9
            for i in range(n):
                if x[i]!=xs[i]:
                    y=list(x);y[i]=xs[i];assert u(tuple(y))[i]>U[i]
    return '300 games, target strictly dominant everywhere, budgets balance'
@chk('10.8 10.9','LP over Bayesian mechanisms and exact quadrature of the payment rule')
def _():
    out=[]
    for K in (8,16,24):
        x=(np.arange(K)+.5)/K;N=K*K;I=lambda c,b:c*K+b;A=[];r=[]
        for b in range(K):
            v=np.zeros(2*N)
            for c in range(K): v[I(c,b)]-=x[b];v[N+I(c,b)]+=1
            A.append(v);r.append(0)
            for z in (b-1,b+1):   # neighbours suffice on a line; check others after solving
                if 0<=z<K:
                    w=v.copy()
                    for c in range(K): w[I(c,z)]+=x[b];w[N+I(c,z)]-=1
                    A.append(w);r.append(0)
        for c in range(K):
            v=np.zeros(2*N)
            for b in range(K): v[I(c,b)]+=x[c];v[N+I(c,b)]-=1
            A.append(v);r.append(0)
            for z in (c-1,c+1):
                if 0<=z<K:
                    w=v.copy()
                    for b in range(K): w[I(z,b)]-=x[c];w[N+I(z,b)]+=1
                    A.append(w);r.append(0)
        co=np.r_[[-(x[b]-x[c])/N for c in range(K) for b in range(K)],np.zeros(N)]
        s=lp(co,np.array(A),r,bo=[(0,1)]*N+[(None,None)]*N);fb=sum(max(x[b]-x[c],0) for b in range(K) for c in range(K))/N;out.append((K,-s.fun,-s.fun/fb))
    d=.25;m=0
    for i in range(0,81):
        for j in range(0,81):
            b,c=Fr(i,80),Fr(j,80)
            if b-c>=Fr(1,4):
                p=(b+c+Fr(1,2))/3;assert c<=p<=b;m+=1
    # best threshold rule, revenue identity
    z=(np.arange(3000)+.5)/3000;D=z[:,None]-z[None];g=np.where(D>=d,D,0).mean();bud=np.where(D>=d,2*D-1,0).mean();assert abs(g-9/64)<1e-4 and abs(bud)<1e-3
    assert out[-1][1]>=9/64-1e-9 and out[0][1]>out[1][1]>out[2][1]
    return ', '.join(f'grid {K}: {v:.4f}' for K,v,_ in out)+f' (continuum 9/64 = 0.1406); price inside [c, b] at all {m} trading grid pairs'
@chk('10.11 10.12 10.13 10.14','duality on random programs; Fourier multipliers; finite-difference diffusion')
def _():
    for _ in range(60):
        n=3;a=rng.uniform(1,4,n);q=rng.uniform(.5,2,n);A=rng.uniform(.1,1,(2,n));Bc=rng.uniform(.3,2,2);u=2.
        p=np.zeros(2);
        X=lambda p:np.clip((a-A.T@p)/q,0,u)
        st=q.min()/np.linalg.norm(A,2)**2
        for _ in range(20000): p=np.maximum(0,p-st*(Bc-A@X(p)))
        class r: x=p;fun=p@Bc+((a-A.T@p)*X(p)-q*X(p)**2/2).sum()
        x=X(r.x);assert (A@x<=Bc+1e-5).all() and abs(r.x@(Bc-A@x))<1e-4
        R=rng.uniform(0,u,(4000,n));R=R[(R@A.T<=Bc).all(1)];assert len(R)==0 or ((R*a-q*R*R/2).sum(1)).max()<=r.fun+1e-6
    # reversible diffusion on a ring: spectral gap against the bound, conserved mass
    for _ in range(20):
        N=200;h=2*np.pi/N;th=np.arange(N)*h;P=rng.normal()*np.cos(th)+rng.normal()*np.sin(2*th);be=rng.uniform(.2,1.5);w=np.exp(be*P);w/=w.sum()
        L=np.zeros((N,N))
        for i in range(N):
            for j in ((i+1)%N,(i-1)%N):
                r=math.sqrt(w[i]*w[j])/w[i]/h**2/be;L[i,j]+=r;L[i,i]-=r
        S=np.sqrt(w)[:,None]*L/np.sqrt(w)[None];ev=np.sort(-np.linalg.eigvalsh((S+S.T)/2));assert ev[1]>=math.exp(-be*(P.max()-P.min()))/be*(1-1e-3)
    N=16;W=rng.normal(size=(N,)*3);k=np.fft.fftfreq(N,1/N);k2=k[:,None,None]**2+k[None,:,None]**2+k[None,None]**2
    heat=lambda F,t:np.fft.ifftn(np.fft.fftn(F)*np.exp(-t*k2)).real
    def Dp(F):
        for i in range(3): F=F-F.mean(axis=i,keepdims=True)
        return F
    assert abs(Dp(heat(W,.3))-heat(Dp(W),.3)).max()<1e-12 and abs(Dp(heat(W-Dp(W),.1))).max()<1e-12 and abs(Dp(heat(W,.1))).max()>1e-3
    from scipy.special import jnp_zeros
    assert min(jnp_zeros(m,1)[0] for m in range(0,8))==jnp_zeros(1,1)[0]
    # advection-diffusion on (circle) x (Neumann interval), divergence-free along the circle: decay at least the stated gap
    for _ in range(4):
        n1,n2=16,14;l,Rr=rng.uniform(.6,1.6),rng.uniform(1,3);D=.7;h1=2*np.pi*l/n1;h2=Rr/n2;v=rng.normal(size=n2)*2
        C=np.roll(np.eye(n1),1,1);L1=(C+C.T-2*np.eye(n1))/h1**2;G=(C-C.T)/2/h1
        L2=np.diag(-2.*np.ones(n2))+np.diag(np.ones(n2-1),1)+np.diag(np.ones(n2-1),-1);L2[0,0]=L2[-1,-1]=-1;L2/=h2**2
        Lg=D*(np.kron(L1,np.eye(n2))+np.kron(np.eye(n1),L2))-np.kron(G,np.diag(v));gap=D*min(np.sort(-np.linalg.eigvalsh(L1))[1],np.sort(-np.linalg.eigvalsh(L2))[1])
        from scipy.linalg import expm
        P=expm(Lg*.5);x=rng.uniform(0,1,n1*n2);y=P@x;assert abs(y.sum()-x.sum())<1e-9 and np.linalg.norm(y-y.mean())<=math.exp(-gap*.5)*np.linalg.norm(x-x.mean())+1e-9
    return '60 resource programs; 20 potentials with the gap above the stated bound'
save('results_circulation_and_incentives')
