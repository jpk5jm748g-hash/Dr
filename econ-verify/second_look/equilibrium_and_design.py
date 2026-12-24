from base import *
@chk('43.9','equilibrium found by iterating prices and revenues, not by the formula')
def _():
    e=0
    for _ in range(300):
        n,H=3,3;A=rng.uniform(0,.2,(n,n));be=rng.uniform(.05,.3,n);th=rng.dirichlet(np.ones(n),H)*rng.uniform(.5,.9,H)[:,None];T=rng.uniform(2,5,H);k=rng.uniform(.5,3,H)
        def eq(t):
            r=.3;V=np.ones(n)
            for _ in range(4000):I=T+t+r*k;V=th.T@I+A@V;r=be@V/k.sum()
            return r,V,I
        t=rng.normal(size=H)*.3;t-=t.mean();r0,V0,I0=eq(np.zeros(H));r1,V1,I1=eq(t);N=np.linalg.inv(np.eye(n)-A);q=be@N;b=th@q;e=max(e,abs((r1-r0)-(b@t)/(k.sum()-q@(th.T@k))))
        # neutral transfer
        u=np.cross(np.ones(3),b);u*=.2/abs(u).max();e=max(e,abs(eq(u)[0]-r0))
        z=np.linalg.inv(np.eye(n)-A.T)@be;assert z.min()>0   # every log price moves with log r
    assert e<1e-9;return f'300 economies, max error {e:.1e}'
@chk('44.9','every balanced transfer on the price lattice tried directly')
def _():
    y=no=0
    for _ in range(4000):
        H=3;X=[(i,j) for i in range(3) for j in range(3)];U=[{x:float(rng.integers(0,5))+(x[0]+x[1])*.5 for x in X} for _ in range(H)];x=[X[int(rng.integers(9))] for _ in range(H)];tot=np.sum(x,0);en=np.array([rng.multinomial(int(c)+int(rng.random()<.2),[1/3]*3) for c in tot]).T
        p=rng.integers(0,4,2)
        if rng.random()<.5:                       # tilt towards supportable cases
            for h in range(H):U[h][x[h]]=max(U[h].values())-.1*(rng.random()<.5)
        C=rng.integers(0,4,(H,H));np.fill_diagonal(C,0);s=en.sum(0)-tot;w=en@p;c=[int(p@np.array(z)) for z in x];b=[c[h]-int(w[h]) for h in range(H)]
        cond=(p@s==0) and all(p@np.array(z)>c[h] for h in range(H) for z in X if U[h][z]>U[h][x[h]]) and all(sum(b[i] for i in A)<=cin(C,A) for A in subs(H))
        direct=False
        if p@s==0:
            T=set()
            E=edges(H)
            lim=range(-9,10)
            for t0 in lim:
                for t1 in lim:
                    t=(t0,t1,-t0-t1)
                    if any(c[h]>w[h]+t[h] for h in range(H)):continue
                    if any(U[h][z]>U[h][x[h]] and p@np.array(z)<=w[h]+t[h] for h in range(H) for z in X):continue
                    if lp(np.zeros(6),-flowrows(H,E),-np.array(t,float),bo=[(0,C[i][j]) for i,j in E]).status==0:direct=True;break
                if direct:break
        assert cond==direct;y+=cond;no+=not cond
    return f'{y} supported and {no} unsupported candidates, no disagreement'
@chk('12.7 12.8','best lottery by LP against all deterministic rules with their charges')
def _():
    g=0;c=0
    for _ in range(40):
        n=2;T=list(it.product((0,1),repeat=2));nA=2;val=rng.uniform(0,3,(n,2,nA));val[:,:,0]=0;cap=4.
        # variables p[t][a], z[t][i]=expected transfer for outcome a (kept per outcome)
        P=lambda t,a:T.index(t)*nA+a;Z=lambda t,i,a:len(T)*nA+(T.index(t)*nA+a)*n+i;N=len(T)*nA*(1+n);cost=np.array([0,rng.uniform(.5,4)])
        A=[];r=[];Ae=[];be=[]
        for t in T:
            v=np.zeros(N);v[[P(t,a) for a in range(nA)]]=1;Ae.append(v);be.append(1)
            for a in range(nA):
                v=np.zeros(N);v[[Z(t,i,a) for i in range(n)]]=1;v[P(t,a)]=cost[a];Ae.append(v);be.append(0)   # transfers pay the real cost exactly
                for i in range(n):
                    v=np.zeros(N);v[P(t,a)]=-val[i,t[i],a];v[Z(t,i,a)]=-1;A.append(v);r.append(0)
                    for sg in (1,-1):v=np.zeros(N);v[Z(t,i,a)]=sg;v[P(t,a)]=-cap;A.append(v);r.append(0)
            for i in range(n):
                u=t[:i]+(1-t[i],)+t[i+1:];v=np.zeros(N)
                for a in range(nA):v[P(u,a)]+=val[i,t[i],a];v[Z(u,i,a)]+=1;v[P(t,a)]-=val[i,t[i],a];v[Z(t,i,a)]-=1
                A.append(v);r.append(0)
        A=np.array(A);Ae=np.array(Ae);ob=np.zeros(N)
        for t in T:
            for a in range(nA):ob[P(t,a)]=-(sum(val[i,t[i],a] for i in range(n))-cost[a])/4
        s=lp(ob,A,r,Ae,be,[(0,1)]*(len(T)*nA)+[(None,None)]*(N-len(T)*nA));assert s.status==0
        best=-9
        for f in it.product(range(nA),repeat=len(T)):
            bo=[(1.,1.) if f[k//nA]==k%nA else (0.,0.) for k in range(len(T)*nA)]+[(None,None)]*(N-len(T)*nA);q=lp(ob,A,r,Ae,be,bo)
            if q.status==0:best=max(best,-q.fun)
        assert -s.fun>=best-1e-9;d=lp(np.r_[r,be],Ae=np.c_[A.T,Ae.T],be=-ob,bo=None) if 0 else None;g=max(g,-s.fun-best);c+=1
        # audit the optimum by replaying every report
        x=s.x
        for t in T:
            for i in range(n):
                U=lambda u:sum(x[P(u,a)]*val[i,t[i],a]+x[Z(u,i,a)] for a in range(nA));assert U(t)>=max(U(t[:i]+(k,)+t[i+1:]) for k in (0,1))-1e-8
    return f'{c} projects; lotteries gain up to {g:.3f} over the best deterministic rule'
@chk('43.3 43.5','a control problem with a known optimum, outer and pure bounds by refinement')
def _():
    # max of 2*X1(t)-type tracking: keep X(t)=int u within c of t/2 at every t, maximise int u over [0,1], u in {0,1}
    c=.05;out=[];pure=[]
    for n in range(1,8):
        N=2**n;h=1/N;eq=h/4;T=np.arange(1,N+1)/N;L=np.tril(np.ones((N,N)))*h
        r=lp(-np.ones(N)*h,np.vstack([L,-L]),np.r_[T/2+c+eq,-(T/2-c-eq)],bo=[(0,1)]*N);out.append(-r.fun+eq)
        # pure bang-bang schedule inside the band on a finer grid
        m=64;x=0;ok=True;K=N*m
        for k in range(K):
            t=(k+1)/K;target=min(.5+c-1/(2*N),1)*0+t/2+min(c-1/N,t/2) if c>1/N else None
            if target is None:ok=False;break
            x+=1/K if x+1/K<=target+1e-12 else 0
            if abs(x-t/2)>c+1e-12:ok=False;break
        pure.append(x if ok else None)
    assert all(a>=b-1e-12 for a,b in zip(out,out[1:])) and out[-1]>=.55-1e-12 and out[-1]-.55<.01 and .55-pure[-1]<.02
    return 'true value 0.55; outer bounds '+', '.join(f'{x:.4f}' for x in out)+f'; pure schedule {pure[-1]:.4f}'
@chk('22.8','two economies with one recorded history')
def _():
    K=100;h=[(100,80,20)]*5
    a=K+sum(y-c-d for y,c,d in h);b=a;assert a==b==100
    # A: cap 100 forever; B: retrofit of Example 13.3 at P=100
    A=[a];B=[b];
    for t in range(9):A.append(A[-1]+100-80-20)
    Y=[130]+[200]*8;C=[82]+[160]*8
    for y,c in zip(Y,C):B.append(B[-1]+y-c-20)
    assert max(A)==100 and B[-1]==288 and B[-1]>=200;return f'after nine periods {A[-1]} against {B[-1]}'
save('results_equilibrium_and_design')
