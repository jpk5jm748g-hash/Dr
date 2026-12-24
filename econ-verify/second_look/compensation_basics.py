from base import *
@chk('1.1 4.1 14.2','flow LP against all cuts')
def _():
    k=0;err=0;bad=0
    for _ in range(1500):
        n=rng.integers(2,6);g=rng.integers(-6,9,n).astype(float);h=rng.integers(-1,6,n).astype(float)
        C=rng.integers(0,5,(n,n))*(rng.random((n,n))<.6);np.fill_diagonal(C,0)
        E=edges(n);B=flowrows(n,E)
        A=np.vstack([np.hstack([-B,np.ones((n,1))]),np.hstack([-B,np.zeros((n,1))])])
        r=lp(np.r_[np.zeros(len(E)),-1],A,np.r_[g,h],bo=[(0,C[i][j]) for i,j in E]+[(None,None)])
        cash=all(h[A].sum()+cin(C,A)>=0 for A in subs(n))
        assert cash==(r.status==0)
        if not cash: bad+=1;continue
        best=min((g[T].sum()+h[[i for i in A if i not in T]].sum()+cin(C,A))/len(T) for A in subs(n) for m in range(1,1<<len(A)) for T in [[A[j] for j in range(len(A)) if m>>j&1]])
        err=max(err,abs(best+r.fun));k+=1
        # 4.1 / 14.2 (no cash rows)
        r=lp(np.r_[np.zeros(len(E)),-1],A[:n],g,bo=[(0,C[i][j]) for i,j in E]+[(None,None)])
        err=max(err,abs(-r.fun-min((g[A].sum()+cin(C,A))/len(A) for A in subs(n))))
    assert err<1e-7; return f'{k} feasible, {bad} infeasible, max error {err:.1e}'
@chk('1.2 6.16 9.5','worst case over the ball by cuts, against sampled shocks and a common-flow LP')
def _():
    w=0;e2=0
    for _ in range(150):
        n=int(rng.integers(2,5));g=rng.normal(1,2,n);B=rng.normal(0,.6,(n,2));C=rng.uniform(0,3,(n,n));np.fill_diagonal(C,0);h=rng.uniform(0,3,n)
        def lam(gg,sub=None):
            v=1e9
            for A in subs(n):
                for m in range(1,1<<len(A)):
                    T=[A[j] for j in range(len(A)) if m>>j&1];R=[i for i in A if i not in T]
                    p=0 if sub is None else np.linalg.norm(B[T].sum(0))
                    v=min(v,(gg[T].sum()-p+h[R].sum()+cin(C,A))/len(T))
            return v
        f=lam(g,1);s=min(lam(g+B@np.array([math.cos(a),math.sin(a)])) for a in np.linspace(0,2*np.pi,181))
        assert s>=f-1e-9; w=max(w,s-f)
        fc=lam(g-np.linalg.norm(B,axis=1));assert fc<=f+1e-9
        E=edges(n);F=flowrows(n,E);gm=g-np.linalg.norm(B,axis=1)
        r=lp(np.r_[np.zeros(len(E)),-1],np.vstack([np.c_[-F,np.ones(n)],np.c_[-F,np.zeros(n)]]),np.r_[gm,h],bo=[(0,C[i][j]) for i,j in E]+[(None,None)])
        e2=max(e2,abs(-r.fun-fc))
    assert w<3e-3 and e2<1e-7; return f'150 economies, sampled worst state within {w:.1e} of the formula, common flow error {e2:.1e}'
@chk('1.3 1.5 16.6 12.4*','box LP against sign-cell vertices of the weight simplex')
def _():
    e=0;k=0;inc=0
    for _ in range(500):
        m,E=4,int(rng.integers(2,5));D=rng.integers(-3,4,(m,E)).astype(float);b=rng.integers(-5,4,m).astype(float);q=rng.integers(0,3,m).astype(float);u=rng.integers(0,4,E).astype(float)
        if q.max()==0: q[0]=1
        r=lp(np.r_[np.zeros(E),-1],np.c_[-D,q],-b,bo=[(0,x) for x in u]+[(None,None)])
        H=lambda y:(u*np.maximum(D.T@y,0)).sum()-y@b
        rows=np.vstack([D.T,np.eye(m)]);V=[]
        for c in it.combinations(range(len(rows)),m-1):
            M=np.vstack([rows[list(c)],np.ones(m)])
            if abs(np.linalg.det(M))<1e-9: continue
            y=np.linalg.solve(M,np.r_[np.zeros(m-1),1]);
            if y.min()>-1e-10: V.append(np.maximum(y,0))
        bad=any(y@q<1e-10 and H(y)<-1e-9 for y in V)
        assert bad==(r.status!=0),(bad,r.status)
        if bad: inc+=1;continue
        e=max(e,abs(-r.fun-min(H(y)/(y@q) for y in V if y@q>1e-10)));k+=1
    assert e<1e-7; return f'{k} consistent, {inc} inconsistent, max error {e:.1e}'
@chk('1.4','complete grid of 32,400 cases in half units')
def _():
    I=[(0,0),(0,1),(1,1),(1,2),(2,2)];ok=no=0
    for (L1,U1),(L2,U2) in it.product(I,I):
        for d12,d21 in it.product((-1,0,1,2),repeat=2):
            P=[(a,b) for a in range(2*L1,2*U1+1) for b in range(2*L2,2*U2+1) if b<=a+2*d12 and a<=b+2*d21]
            D=[[0,d12],[d21,0]];neg=d12+d21<0
            L=(L1,L2);U=(U1,U2)
            feas=not neg and all(L[j]<=U[i]+D[i][j] for i in(0,1) for j in (0,1))
            assert feas==bool(P)
            for x1,x2,y1,y2 in it.product((-1,0,2),repeat=4):
                if not P: no+=1;continue
                ok+=1;x=(x1,x2);y=(y1,y2)
                br=max(min(2*x1-a,2*x2-b,2*y1+a,2*y2+b) for a,b in P)
                f=min(min(Fr(x[i]-L[j]+D[i][j]),Fr(y[j]+U[i]+D[i][j]),Fr(x[i]+y[j]+D[i][j],2)) for i in(0,1) for j in (0,1))
                assert f*2==br
    assert (ok,no)==(19035,13365); return f'{ok} with a payment, {no} without, no disagreement'
@chk('2.10','eigenvalues of the antiperiodic cycle and exact decay')
def _():
    e=0
    for n in range(2,60):
        S=np.roll(np.eye(n),1,axis=0);S[0,n-1]=-1;L=2*np.eye(n)-S-S.T
        ev=np.sort(np.linalg.eigvalsh(L));f=np.sort([4*math.sin((2*k+1)*math.pi/(2*n))**2 for k in range(n)]);e=max(e,abs(ev-f).max())
    assert e<1e-12;return f'n = 2..59, max error {e:.1e}'
@chk('3.12 3.18 3.11','simulation of the one-sector household map and of random networks')
def _():
    def V(d,A,v,k):
        n=len(d);r=lp(-v@(np.eye(n)),np.vstack([np.eye(n),np.linalg.inv(np.eye(n)-A)]),np.r_[d,k],bo=[(0,None)]*n);return -r.fun
    # two fixed points without small gain; collapse of the interval with positive demand
    for d0 in (Fr(0),Fr(1,1000)):
        l,u=Fr(0),Fr(1)
        for n in range(30): l,u=min(2*l+d0,Fr(1)),min(2*u+d0,Fr(1))
        assert (u-l==1) if d0==0 else (u==l==1)
    gap=[];mx=0
    for _ in range(12):
        n=2;A=rng.uniform(0,.35,(n,n));v=np.ones(n)-A.sum(0);C=rng.uniform(0,.3,n);om=rng.uniform(0,6.28,3)
        aK,aL,ah=rng.uniform(.3,.7,3);eta=.6;k=[rng.uniform(0,5,n),rng.uniform(0,5,n)];h=[0.,9.]
        for t in range(160):
            th=om*t;z=1+.5*np.cos(th[:n]);h=[ah*h[s]+eta*V(.2+C*h[s],A,np.maximum(v,.05),k[s])+.1*(1+math.sin(th[2])) for s in (0,1)]
            k=[aK*k[s]+z for s in (0,1)];mx=max(mx,*h)
        gap.append(abs(h[0]-h[1]))
    assert max(gap)<1e-6;return f'12 forced networks, two starts merge to {max(gap):.1e}; the two exact examples behave as stated'
@chk('4.2 6.2*','money thresholds with square-root utility, flow LP against the cut test')
def _():
    k=0
    for _ in range(400):
        n=3;m=rng.uniform(.5,4,n);q=rng.uniform(-1,1,n);base=rng.uniform(.2,2,n)
        d=np.where(base-q>0,np.maximum(base-q,0)**2,0)-m      # sqrt(m+t)+q>=base
        C=rng.uniform(0,2,(n,n));np.fill_diagonal(C,0);E=edges(n);B=flowrows(n,E)
        r=lp(np.zeros(len(E)),-B,-np.maximum(d,-m),bo=[(0,C[i][j]) for i,j in E])
        cut=min(-np.maximum(d,-m)[A].sum()+cin(C,A) for A in subs(n))
        if abs(cut)<1e-9: continue
        assert (r.status==0)==(cut>=0);k+=1
    return f'{k} economies, no disagreement'
@chk('4.3 9.6','state by state and partitioned settlements by LP')
def _():
    e=0
    for _ in range(150):
        n=3;S=3;g=rng.uniform(-3,4,(S,n));C=rng.uniform(0,2,(n,n));np.fill_diagonal(C,0);E=edges(n);B=flowrows(n,E)
        lam=lambda gg:min((gg[A].sum()+cin(C,A))/len(A) for A in subs(n))
        # partition {0,1},{2}: joint LP with shared columns
        N=len(E);A=[];b=[]
        for s in range(S):
            blk=0 if s<2 else 1
            for i in range(n):
                row=np.zeros(2*N+1);row[blk*N:(blk+1)*N]=-B[i];row[-1]=1;A.append(row);b.append(g[s,i])
        r=lp(np.r_[np.zeros(2*N),-1],np.array(A),b,bo=[(0,C[i][j]) for i,j in E]*2+[(None,None)])
        e=max(e,abs(-r.fun-min(lam(g[:2].min(0)),lam(g[2]))))
    # example 9.7
    st=[(0,3,3),(3,0,3),(3,3,0)];mins=lambda c:sum(min(s[i] for s in c) for i in range(3))
    assert all(mins(c)>=3 for c in it.combinations(st,2)) and mins(st)==0
    for n in range(2,7):
        S=[[0 if i==j else n for i in range(n)] for j in range(n)]
        assert sum(min(s[i] for s in S) for i in range(n))==0 and all(sum(min(s[i] for s in S if s is not o) for i in range(n))>=n for o in S)
    assert e<1e-7;return f'150 economies, max error {e:.1e}; Example 9.7 and the sharp families n = 2..6 hold'
@chk('4.4','recurrence against the largest path deficit on random trees')
def _():
    for _ in range(3000):
        n=int(rng.integers(1,14));par=[-1]+[int(rng.integers(0,i)) for i in range(1,n)];a=rng.integers(-6,7,n);l=rng.integers(0,5,n)
        M=[0]*n
        for v in range(n-1,-1,-1): M[v]=max([0,l[v]-a[v]]+[M[w]-a[v] for w in range(n) if par[w]==v])
        s=[0]*n
        for v in range(n): s[v]=a[v]+(s[par[v]] if v else 0)
        assert M[0]==max(0,max(l[v]-s[v] for v in range(n)))
    return '3000 trees, exact'
CW=3
G=lambda x:[(-3*x,8*x-x*x,2*x,-x),(-4*x,7*x-x*x,x,-x),(-2*x,6*x-x*x,3*x,-2*x)]
Cc={(1,0):6,(1,3):2,(2,0):CW,(2,3):2}
def lam(g,C=Cc):
    return min((sum(g[i] for i in A)+sum(c for (i,j),c in C.items() if i not in A and j in A))/Fr(len(A)) for A in subs(4))
@chk('4.5 4.6 4.7','exact rational cuts on 1/400 grids and LP for the expansion')
def _():
    for j in range(0,1601):
        x=Fr(j,400);ad=min(lam(g) for g in G(x));gm=[min(g[i] for g in G(x)) for i in range(4)];st=lam(gm)
        if x<=2: assert ad==min((3*x-x*x)/4,(8-4*x)/3)
        else: assert ad<0
        if x<=1: assert st==(x-x*x)/4
        else: assert st<0
        assert ad<=Fr(9,16) and (ad<Fr(9,16) or x==Fr(3,2))
    H=lambda x:Fr(14,3)*x-x*x
    assert H(Fr(7,3))==Fr(49,9) and H(Fr(2))==Fr(16,3) and H(Fr(1))==Fr(11,3)
    x=7/3;E=list(Cc);B=flowrows(4,E);N=4
    A=[];b=[]
    for s,g in enumerate(G(x)):
        for i in range(4):
            r=np.zeros(3*N+N);r[s*N:(s+1)*N]=-B[i];A.append(r);b.append(g[i])
        for e in range(4):
            r=np.zeros(4*N);r[s*N+e]=1;r[3*N+e]=-1;A.append(r);b.append(Cc[E[e]])
    r=lp(np.r_[np.zeros(3*N),np.ones(N)],np.array(A),b,bo=[(0,None)]*(4*N));assert abs(r.fun-5/3)<1e-9
    return '1601 levels exact; least added capacity 5/3'
@chk('4.8 4.9 6.11 24.1 24.2 24.3 17.1','all deterministic truthful rules on report grids, by enumeration')
def _():
    # enumerate monotone allocations on a k x k grid; payments by difference constraints; check price structure
    from itertools import product
    tot=feas=0;K=5
    ty=[Fr(i,K-1) for i in range(K)]
    # monotone allocation = staircase: for each c the least traded buyer index s[c], nondecreasing
    for s in it.combinations_with_replacement(range(K+1),K):
        q=[[1 if b>=s[c] else 0 for b in range(K)] for c in range(K)];tot+=1
        if not any(map(sum,q)): continue
        # one balanced payment p[b][c]; all payments equal on trades in DSIC (same allocation) and 0 without trade
        # so p is one number per connected trade set; check feasibility interval by Bellman-Ford
        N=K*K;idx=lambda b,c:b*K+c;cons=[]
        for b in range(K):
            for c in range(K):
                if not q[c][b]: cons+= [(N,idx(b,c),Fr(0)),(idx(b,c),N,Fr(0))]
                else: cons+=[(N,idx(b,c),ty[b]),(idx(b,c),N,-ty[c])]   # p<=b, p>=c
                for b2 in range(K): # ty_b q - p >= ty_b q' - p'  -> p - p' <= ty_b (q-q')
                    cons.append((idx(b2,c),idx(b,c),ty[b]*(q[c][b]-q[c][b2])))
                for c2 in range(K): # p - ty_c q >= p' - ty_c q' -> p' - p <= ty_c(q'-q)
                    cons.append((idx(b,c),idx(b,c2),ty[c]*(q[c2][b]-q[c][b])))
        d=[Fr(0)]*(N+1);ok=True
        for r in range(N+2):
            ch=False
            for i,j,w in cons:
                if d[i]+w<d[j]: d[j]=d[i]+w;ch=True
            if not ch: break
        else: ok=False
        if ok:
            feas+=1;pr={d[idx(b,c)]-d[N] for b in range(K) for c in range(K) if q[c][b]};assert len(pr)==1
            p=pr.pop()
            for b in range(K):
                for c in range(K):
                    if q[c][b]: assert ty[c]<=p<=ty[b]
                    if ty[c]<p<ty[b]: assert q[c][b]
        eff=all(q[c][b]==(b>c) for b in range(K) for c in range(K) if b!=c)
        assert not (eff and ok)
    from math import comb
    # integrals 1/8,1/6, uniform price (b-c)^2
    x=(np.arange(2000)+.5)/2000;F=np.maximum(x[:,None]-x[None],0).mean();assert abs(F-1/6)<1e-3
    for p in (.3,.5,.8): assert abs((np.where((x[:,None]>=p)&(x[None]<=p),x[:,None]-x[None],0)).mean()-p*(1-p)/2)<1e-3
    return f'{tot} monotone rules on a 5-point grid, {feas} implementable, each with one price; none efficient'
@chk('4.10 4.11 6.8 6.9 6.10 14.1','exhaustive small cases')
def _():
    for a in range(0,21):   # fixed pie
        for b in range(0,21-a): assert not (a>=10 and b>=10 and a+b>20)
    # weighted log surplus allocation: KKT against random feasible points
    for _ in range(200):
        n=4;a=rng.uniform(.2,2,n);b=rng.uniform(.2,2,n);S=rng.uniform(.1,5);lo,hi=1e-9,1e6
        for _ in range(200):
            m=math.sqrt(lo*hi);z=np.maximum(0,a/m-b)
            if z.sum()>S: lo=m
            else: hi=m
        v=(a*np.log1p(z/b)).sum();R=rng.dirichlet(np.ones(n),300)*S
        assert v>=(a*np.log1p(R/b)).sum(1).max()-1e-9
    for _ in range(3000):    # headcount
        r=int(rng.integers(1,8));d=rng.integers(1,9,r);S=int(rng.integers(0,25))
        br=max(len(c) for k in range(r+1) for c in it.combinations(range(r),k) if d[list(c)].sum()<=S)
        assert br==max(k for k in range(r+1) if np.sort(d)[:k].sum()<=S)
    for _ in range(2000):    # zero-sum transfers and public project
        n=4;D=rng.integers(-5,6,n);w=rng.dirichlet(np.ones(n));t=w*D.sum()-D;assert abs(t.sum())<1e-9 and np.allclose(D+t,w*D.sum())
    return 'fixed pie, 200 log allocations, 3000 headcounts, 2000 transfers'
save('results_compensation_basics')
