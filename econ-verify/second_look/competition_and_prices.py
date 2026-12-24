from base import *
@chk('5.2 5.3 6.5 6.6 6.7','best replies, 2,000-point grids and joint maximization')
def _():
    e=0;w=0
    for _ in range(120):
        n=int(rng.integers(2,5));b=rng.uniform(.5,2);d0=rng.uniform(1,5);h=rng.uniform(.3,1);r=rng.uniform(0,.8);c=rng.uniform(.5,2)
        a=d0+c;s=rng.uniform(.05,1);k=1/(b*(n+1)**2);M=rng.uniform(.5,3);gam=rng.uniform(.3,4)*2*n*n*k*s*s
        # stage 2 : d+sX margin common
        X=rng.uniform(0,n*M);q=(d0+s*X)/(b*(n+1));p,qq=br_cour(a+s*X,b,[c]*n);e=max(e,abs(qq-q).max())
        u=lambda xi,Xo:k*(d0+s*(xi+Xo))**2-gam*xi**2/2
        def xi_(m):
            bb=gam-2*m*n*k*s*s;return M if bb<=0 else min(M,2*m*k*s*d0/bb)
        g=np.linspace(0,M,2001);xN=xi_(1);xC=xi_(n)
        w=max(w,u(g,(n-1)*xN).max()-u(xN,(n-1)*xN))          # Nash
        J=n*k*(d0+s*n*g)**2-n*gam*g**2/2; w=max(w,J.max()-(n*k*(d0+s*n*xC)**2-n*gam*xC**2/2))
        Rnd=rng.uniform(0,M,(400,n));w=max(w,(n*k*(d0+s*Rnd.sum(1))**2-gam*(Rnd**2).sum(1)/2).max()-(n*k*(d0+s*n*xC)**2-n*gam*xC**2/2))
        f=lambda x:k*(d0+s*n*x)**2-gam*x*x/2
        assert xC>=xN-1e-12 and f(xC)>=f(xN)-1e-12
        B=n+n*n/2;W=lambda x:B*k*(d0+s*n*x)**2-n*gam*x*x/2
        bn=gam-2*n*n*k*s*s;xB=xi_(B)
        xP=M if bn<=0 else min(xB,4*n*k*s*d0/bn-xN)
        ok=(g>=xN-1e-12)&(f(g)>=f(xN)-1e-12)
        w=max(w,W(g[ok]).max()-W(xP) if ok.any() else 0); assert f(xP)>=f(xN)-1e-9 and xP>=xN-1e-9
    assert e<1e-8 and w<1e-9;return f'120 markets, quantity error {e:.1e}, no better point on any grid'
@chk('5.4 6.17 11.6 20.5*','permutations against dividends, core tests by enumeration')
def _():
    e=0
    for _ in range(200):
        n=int(rng.integers(2,6));N=1<<n
        md=np.zeros(N);kind=rng.integers(0,2)
        for T in range(1,N): md[T]=rng.uniform(0,1) if kind else rng.normal()
        v=np.array([sum(md[T] for T in range(1,N) if T&~S==0) for S in range(N)])
        # inversion
        for T in range(N): e=max(e,abs(sum((-1)**(bin(T).count('1')-bin(S).count('1'))*v[S] for S in range(N) if S&~T==0)-md[T]))
        ph=np.zeros(n)
        for pi in it.permutations(range(n)):
            A=0
            for i in pi: ph[i]+=v[A|1<<i]-v[A];A|=1<<i
        ph/=math.factorial(n);sh=[sum(md[T]/bin(T).count('1') for T in range(1,N) if T>>i&1) for i in range(n)];e=max(e,abs(ph-sh).max())
        sm=all(v[S|T]+v[S&T]>=v[S]+v[T]-1e-12 for S in range(N) for T in range(N))
        if kind: assert sm
        if sm: assert all(sum(ph[i] for i in range(n) if S>>i&1)>=v[S]-1e-9 for S in range(1,N))
    assert e<1e-9;return f'200 games, max error {e:.1e}'
@chk('5.5 5.6','payoff streams summed term by term')
def _():
    for _ in range(4000):
        uC,D=rng.uniform(1,3),rng.uniform(0,2);uN=uC-rng.uniform(.01,1);de=rng.uniform(0,.99)
        t=np.arange(6000);good=(uC*de**t).sum();dev=uC+D+(uN*de**t[1:]).sum()
        thr=D/(D+uC-uN)
        if abs(de-thr)>1e-3 : assert (good>=dev)==(de>=thr)
        f0,ty=rng.uniform(0,1,2);
        # value by iterating the recursion
        VB=uN/(1-de);VG=0
        for _ in range(60 if de<.6 else 3000 if de>.97 else 700): VG=uC+de*((1-f0)*VG+f0*VB)
        Dy=rng.uniform(-1,2);lhs=uC+Dy+de*((1-ty)*VG+ty*VB)-VG;x=de*(ty-f0)*(uC-uN)/(1-de*(1-f0))-Dy
        if abs(x)>1e-3: assert (lhs<=0)==(x>=0)
        A=(1-f0)*Dy+(ty-f0)*(uC-uN)
        if abs(x)>1e-3: assert (Dy<=de*A)==(x>=0)
    return '4000 parameter sets, no disagreement'
@chk('6.1 6.3 6.2','clearing by bisection, budget-constrained demand by projected search')
def _():
    e=0;k=0
    for _ in range(300):
        n,K=3,2;a=rng.uniform(1,6,(n,K));ka=rng.uniform(1,4,K);M=rng.uniform(5,30,n)
        D=lambda p,mu:np.maximum(a-mu[:,None]*p,0)
        lo=np.zeros(K);hi=a.max(0)
        for _ in range(80):
            m=(lo+hi)/2;z=np.maximum(a-m,0).sum(0)-ka*m;lo=np.where(z>0,m,lo);hi=np.where(z>0,hi,m)
        p=(lo+hi)/2
        # price iteration, contraction factor
        for j in range(K):
            eta=rng.uniform(.05,1.95)/(n+ka[j]);f=max(abs(1-eta*ka[j]),abs(1-eta*(n+ka[j])))
            x,y=rng.uniform(0,8,2);g=lambda q:max(0,q+eta*(np.maximum(a[:,j]-q,0).sum()-ka[j]*q))
            if x!=y: assert abs(g(x)-g(y))<=f*abs(x-y)+1e-12
            for _ in range(int(60/(1-f)) if f<.999 else 0): x=g(x)
            if f<.999: e=max(e,abs(x-p[j]))
        # budget-constrained household: mu by bisection vs random feasible bundles
        I=rng.uniform(0,6);h=0;q0=np.maximum(a[h]-p,0)
        if p@q0>I:
            l,u=1.,1e4
            for _ in range(100):
                mm=(l+u)/2
                if p@np.maximum(a[h]-mm*p,0)>I: l=mm
                else: u=mm
            q0=np.maximum(a[h]-u*p,0)
        U=lambda q:(a[h]*q-q*q/2).sum(-1)+I-q@p
        R=rng.uniform(0,6,(4000,K));R=R[R@p<=I]
        if len(R): assert U(R).max()<=U(q0)+1e-9
        k+=1
    # settlement intervals: all 13,824 cases
    c=0
    E=edges(3);IV=[(l,h) for l in(-1,0,1) for h in (-1,0,1) if l<=h]
    for m in range(64):
        cap=[m>>i&1 for i in range(6)]
        T=set()
        for f in it.product(*[range(x+1) for x in cap]):
            t=[0]*3
            for (i,j),x in zip(E,f): t[i]-=x;t[j]+=x
            T.add(tuple(t))
        for iv in it.product(IV,repeat=3):
            br=any(all(l<=x<=h for x,(l,h) in zip(t,iv)) for t in T)
            cut=all(sum(iv[i][0] for i in A)<=sum(cap[e] for e,(i,j) in enumerate(E) if i not in A and j in A) and sum(iv[i][1] for i in A)>=-sum(cap[e] for e,(i,j) in enumerate(E) if i in A and j not in A) for A in subs(3))
            assert br==cut;c+=1
    assert c==13824 and e<1e-6;return f'300 markets, price error {e:.1e}; all {c} interval cases agree'
@chk('6.4','exact three-household economy with free transfers')
def _():
    # household 3 owner; prices 5/2; guarantee = min(9/4,3-C+2k,(15/2-C)/3)
    for C in np.linspace(0,8,161):
        for k in np.linspace(0,4,41):
            # gains with z paid by each donor (they may differ)
            r=lp([0,0,-1],[[1,0,1],[0,1,1],[-1,-1,1]],[2.25,2.25,3-C],bo=[(0,k),(0,k),(None,None)])
            v=min(2.25,3-C+2*k,(7.5-C)/3);assert abs(-r.fun-v)<1e-9
            assert (v>=-1e-9)==(C<=min(7.5,3+2*k)+1e-9)
    # unconstrained utilities at baseline and after innovation
    a=np.array([[6,4],[4,6],[5,5]],float)
    def eq(ka,C):
        p=15/(3+ka);q=a-p;y=ka*p;pi=2*ka*p*p/2;m=20-q@np.array([p,p]);m[2]+=pi-C;return (a*q-q*q/2).sum(1)+m,m,pi
    u0,m0,p0=eq(2,0);u1,m1,p1=eq(3,4);assert np.allclose(u0,(25,25,42)) and np.allclose(u1-u0,(2.25,2.25,-1)) and np.allclose(m1,(7.5,7.5,22.25)) and (p0,p1)==(18,18.75)
    return '6,601 cost and capacity pairs, exact baseline utilities'
@chk('6.12 24.6 24.4','LP over all truthful random rules on type grids')
def _():
    out=[]
    for K in (6,8,11):
        x=(np.arange(K)+.5)/K;N=K*K;I=lambda c,b:c*K+b   # q, p ; types at midpoints of cells
        A=[];r=[]
        def row(d,rhs): 
            v=np.zeros(2*N)
            for i,w in d: v[i]+=w
            A.append(v);r.append(rhs)
        for c in range(K):
            for b in range(K):
                row([(N+I(c,b),1),(I(c,b),-x[b])],0);row([(N+I(c,b),-1),(I(c,b),x[c])],0)
                for z in range(K):
                    if z!=b: row([(I(c,z),x[b]),(N+I(c,z),-1),(I(c,b),-x[b]),(N+I(c,b),1)],0)
                    if z!=c: row([(I(z,b),-x[c]),(N+I(z,b),1),(I(c,b),x[c]),(N+I(c,b),-1)],0)
        co=np.r_[[-(x[b]-x[c])/N for c in range(K) for b in range(K)],np.zeros(N)]
        s=lp(co,np.array(A),r,bo=[(0,1)]*N+[(None,None)]*N);pp=max(sum(x[b]-x[c] for c in range(K) for b in range(K) if x[c]<=p<=x[b])/N for p in x)
        out.append((K,-s.fun,pp));assert -s.fun>=pp-1e-9
    # discrete gap closes with K
    gaps=[v-p for _,v,p in out]
    # worst-case ratio for minimal gain: random rules, grid multiples
    for K,m in ((5,2),(6,2),(7,3),(9,3)):   # types 0..K-1 /(K-1), need gain >= m steps
        x=np.arange(K)/(K-1)
        # additive representation: lottery over prices located between/at grid points
        pts=[j/2 for j in range(2*(K-1)+1)]
        A=[];r=[]
        for c in range(K):
            for b in range(c+m,K): A.append([-1. if c<=p<=b else 0 for p in pts]+[1.]);r.append(0)
        s=lp(np.r_[np.zeros(len(pts)),-1],np.array(A),r,[np.r_[np.ones(len(pts)),0]],[1],[(0,1)]*len(pts)+[(None,None)])
        # disjoint closed grid intervals of length m
        disj=(K)//(m+1);assert abs(-s.fun-1/disj)<1e-9
    for d in np.linspace(.03,1,98):
        k=max(1,math.ceil(1/d-1e-12)-1);pr=[j*(1-d)/k for j in range(1,k+1)]
        assert pr[0]<=d+1e-12 and all(q-p<=d+1e-12 for p,q in zip(pr,pr[1:])) and (k==1 or k*d<1)
    return 'best random rule on grids of '+', '.join(f'{K}: {v:.4f} (posted price {p:.4f})' for K,v,p in out)+'; minimax ratios equal 1/k'
@chk('6.13 6.14','greatest fixed point over all 50 states')
def _():
    S=[(s,r,b) for s in range(2,7) for r in range(5) for b in (0,1)]
    def nxt(x):
        s,r,b=x;o=[]
        for h in (1,2,3):
            for j in (0,1):
                if j and not (b==0 and h==1 and r>=2): continue
                o.append([(min(6,s+a-h),min(4,r+h-1+b-2*j-d),b+j) for a,d in ((1,1),(2,0))])
        return o
    K=set(S);n=0
    while 1:
        P={x for x in S if x in K and any(all(y in K for y in o) for o in nxt(x))};n+=1
        if P==K:break
        K=P
    old={x for x in K if x[2]==0};assert len(K)==39 and len(old)==14 and old=={(s,r,0) for s in range(2,7) for r in range(5) if r+(s-2)//2>=3}
    return f'39 safe states (14 old, 25 clean) after {n} rounds'
@chk('6.15 6.9','random monotone utilities; veto game enumerated')
def _():
    for _ in range(2000):
        a=rng.uniform(0,5,4);b=a+rng.uniform(-.2,1,4);f=(b>=a).all()
        W=rng.uniform(0,1,(50,4));W[:4]=np.eye(4)
        assert f==bool((np.minimum(b/W.clip(1e-9),99).min(1)>=np.minimum(a/W.clip(1e-9),99).min(1)-1e-12).all() and (W[:4]@b>=W[:4]@a).all()) or not f
        n=3;v=rng.integers(-2,6,n);h=rng.integers(-1,5,n)
        for o in it.product((0,1),repeat=n-1):
            for i in range(n):
                g=[ (v[i]-h[i]) if (acc and all(o)) else 0 for acc in (0,1)]
                assert g[int(v[i]>=h[i])]==max(g)
    return '2000 draws'
save('results_competition_and_prices')
