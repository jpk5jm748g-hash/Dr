from base import *
def pref(E,o,n):
    d=[0]*n;m=[0]*n
    for e in o:
        i,j,q=E[e];d[i]+=q;d[j]-=q
        for k in (i,j): m[k]=max(m[k],d[k])
    return tuple(m)
def front(V): return {a for a in V if not any(b!=a and all(x<=y for x,y in zip(b,a)) for b in V)}
def allP(E,n): return front({pref(E,o,n) for o in it.permutations(range(len(E)))})
def recP(E,n):
    P={0:{(0,)*n}}
    for S in range(1,1<<len(E)):
        d=[0]*n
        for k,(i,j,q) in enumerate(E):
            if S>>k&1:d[i]+=q;d[j]-=q
        P[S]=front({tuple(max(x,y) for x,y in zip(b,d)) for k in range(len(E)) if S>>k&1 for b in P[S^(1<<k)]})
    return P
def rE(n,m,mx=4): 
    o=[]
    while len(o)<m:
        i,j=rng.integers(0,n,2)
        if i!=j:o.append((int(i),int(j),int(rng.integers(1,mx+1))))
    return o
def Lq(E,n): return min(sum(v) for v in allP(E,n)) if E else 0
@chk('18.2 18.3 18.7 18.8','journal entries replayed in rational arithmetic')
def _():
    for _ in range(2000):
        M,E=Fr(int(rng.integers(1,20))),Fr(int(rng.integers(0,20)));L=Fr(int(rng.integers(0,40)));i=Fr(int(rng.integers(0,int(M+L)+1)));R=M+E
        dep,loan,eq=M,Fr(0),E;ch=lambda:R+loan==dep+eq
        loan+=L;dep+=L;assert ch() and dep-loan==M;dep-=i;eq+=i;assert ch() and dep>=0;dep+=i;eq-=i;dep-=L;loan-=L;assert ch() and (dep,loan,eq)==(M,0,E)
        kw=Fr(int(rng.integers(1,9)),20);rho=Fr(int(rng.integers(1,11)),10);hC=Fr(int(rng.integers(0,40)));l=min(E/kw,R/rho-M,hC)
        for x in (l,l+Fr(1,1000)): assert (E>=kw*x and R>=rho*(M+x) and x<=hC)==(x<=l)
        a=rng.integers(0,9,(5,5));assert (a-a.T).sum()==0
    return '2000 balance sheets, every entry balances'
@chk('18.4 18.5 18.11 45.13','all orders of up to six payments')
def _():
    c=0
    for _ in range(150):
        n=int(rng.integers(2,5));E=rE(n,int(rng.integers(1,7)));P=recP(E,n);assert P[(1<<len(E))-1]==allP(E,n);c+=math.factorial(len(E))
        # prefix rule by replay with minimal and slightly lower balances
        o=list(rng.permutation(len(E)));b=pref(E,o,n)
        def run(b):
            b=list(b)
            for e in o:
                i,j,q=E[e]
                if b[i]<q:return False
                b[i]-=q;b[j]+=q
            return True
        assert run(b)
        for k in range(n):
            if b[k]:assert not run([x-(z==k) for z,x in enumerate(b)])
    for x10 in range(1,10):
        x,f=Fr(x10,10),1-Fr(x10,10);best=99
        for o in it.permutations(range(3)):
            d=[Fr(0)]*3;m=[Fr(0)]*3
            for i in o:
                m[i]=max(m[i],d[i]+x+f);d[i]+=x+f;d[(i+1)%3]-=x;d[(i+2)%3]-=f
            best=min(best,sum(m))
        assert best==1+min(x,f)
    return f'150 ledgers, {c} orders, frontier identical'
@chk('18.9 18.10 18.12 18.13 18.15','exhaustive orders on small ledgers')
def _():
    for _ in range(300):
        n=4;E=rE(n,int(rng.integers(1,7)));d=np.zeros(n,int)
        for i,j,q in E:d[i]+=q;d[j]-=q
        # reversal
        A=allP(E,n);B=allP([(j,i,q) for i,j,q in E],n);assert B=={tuple(int(x-y) for x,y in zip(a,d)) for a in A}
        L=min(map(sum,A));
        comp=list(range(n))
        for i,j,q in E: comp=[comp[i] if c==comp[j] else c for c in comp]
        lb=sum(max(max(q for i,j,q in E if comp[i]==c),sum(max(int(d[k]),0) for k in range(n) if comp[k]==c)) for c in {comp[i] for i,j,q in E});assert L>=lb
    # Euler: equal amounts, balanced
    for _ in range(200):
        n=5;E=[]
        while len(E)<3:
            c=list(rng.permutation(n)[:rng.integers(2,4)])
            if len(E)+len(c)>7:break
            E+=[(int(a),int(b),2) for a,b in zip(c,c[1:]+c[:1])]
        comp=list(range(n))
        for i,j,q in E: comp=[comp[i] if c==comp[j] else c for c in comp]
        assert Lq(E,n)==2*len({comp[i] for i,j,q in E})
    ex=[(1,0,1),(1,2,2),(2,0,1),(2,1,2)];assert Lq(ex,3)==3
    
    # disconnected interaction and examples
    for _ in range(60):
        E1=rE(2,2);E2=[(i+2,j+2,q) for i,j,q in rE(2,2)];E=E1+E2;P=recP(E,4);l={S:min(map(sum,P[S])) for S in P}
        mu=lambda S:sum((-1)**(bin(S).count('1')-bin(T).count('1'))*l[T] for T in P if T&~S==0)
        for S in P:
            if S&3 and S>>2: assert mu(S)==0
    L=lambda E:Lq(E,3);assert L([(0,1,5),(0,2,5)])==10 and L([(0,1,5),(0,2,5),(1,0,5)])==5
    X=[(0,2,1),(1,0,1)];Y=[(0,1,1),(1,0,1),(1,2,1)];assert (L(X),L(Y),L([(1,0,1)]),L([(0,1,1),(1,0,1),(1,2,1),(0,2,1)]))==(1,1,1,2)
    # net settlement by LP
    e=0
    for _ in range(200):
        D=rng.integers(0,5,(4,4)).astype(float);np.fill_diagonal(D,0);net=D.sum(0)-D.sum(1);Ed=edges(4);r=lp(np.ones(12),Ae=flowrows(4,Ed),be=net,bo=[(0,None)]*12);e=max(e,abs(r.fun-np.maximum(-net,0).sum()))
    assert e<1e-9;return '300 reversals, 200 Euler ledgers, 60 disconnected ledgers, the 2-against-3 example and the lattice examples'
@chk('18.14 18.16 18.17 18.22','count recursion, block formula and buckets against all orders')
def _():
    for _ in range(150):
        n=3;k=int(rng.integers(1,4));Ty=rE(n,k);nu=[int(rng.integers(1,3)) for _ in Ty];E=[t for t,c in zip(Ty,nu) for _ in range(c)]
        P={}
        for z in it.product(*[range(c+1) for c in nu]):
            d=[0]*n
            for (i,j,q),c in zip(Ty,z):d[i]+=q*c;d[j]-=q*c
            P[z]={(0,)*n} if not any(z) else front({tuple(max(x,y) for x,y in zip(b,d)) for j in range(k) if z[j] for b in P[z[:j]+(z[j]-1,)+z[j+1:]]})
        assert P[tuple(nu)]==allP(E,n)
    for _ in range(200):   # blocks {0,1} and {2,3}, external edges only from first to second block
        E1=[(int(a),1-int(a),int(rng.integers(1,5))) for a in rng.integers(0,2,rng.integers(1,4))];E2=[(2+int(a),3-int(a),int(rng.integers(1,5))) for a in rng.integers(0,2,rng.integers(1,3))];X=[(int(rng.integers(0,2)),2+int(rng.integers(0,2)),int(rng.integers(1,5))) for _ in range(rng.integers(0,3))]
        E=E1+E2+X;D=[0]*4;a=[0]*4
        for i,j,q in E:D[i]+=q;D[j]-=q
        for i,j,q in X:a[j]+=q
        tot=0
        for Ec,C in ((E1,(0,1)),(E2,(2,3))): tot+=min(sum(max(0,x[i]-a[i],D[i]) for i in C) for x in allP(Ec,4))
        assert tot==Lq(E,4)
    for _ in range(40):   # external edges fixed, internal subsets free
        E1=[(0,1,int(rng.integers(1,4))),(1,0,int(rng.integers(1,4)))];E2=[(2,3,int(rng.integers(1,4))),(3,2,int(rng.integers(1,4)))];X=[(0,2,int(rng.integers(1,4))),(1,3,int(rng.integers(1,4)))]
        g={S:Lq(X+[e for k,e in enumerate(E1+E2) if S>>k&1],4) for S in range(16)}
        for A in range(16):
            if A&3 and A>>2: assert sum((-1)**(bin(A).count('1')-bin(S).count('1'))*g[S] for S in range(16) if S&~A==0)==0
    for _ in range(200):  # DAG
        E=[(min(i,j),max(i,j),q) for i,j,q in rE(4,6)];D=[0]*4
        for i,j,q in E:D[i]+=q;D[j]-=q
        assert Lq(E,4)==sum(max(x,0) for x in D)
    for _ in range(150):
        n=3;B=[rE(n,int(rng.integers(1,4))) for _ in range(3)];E=sum(B,[]);ix=[];c=0
        for b in B:ix.append(range(c,c+len(b)));c+=len(b)
        A={pref(E,x+y+z,n) for x in it.permutations(ix[0]) for y in it.permutations(ix[1]) for z in it.permutations(ix[2])}
        D=[np.zeros(n,int)];O=[]
        for b in B:
            d=D[-1].copy();o=np.zeros(n,int)
            for i,j,q in b:d[i]+=q;d[j]-=q;o[i]+=q
            D.append(d);O.append(o)
        R=np.maximum(0,np.max([D[t]+O[t] for t in range(3)],0));assert tuple(R)==tuple(np.max(list(A),0))
        F=front({tuple(np.max([np.maximum(D[t]+np.array(b[t]),0) for t in range(3)],0)) for b in it.product(*[allP(x,n) for x in B])});assert F==front(A)
    return '150 typed ledgers, 200 two-block ledgers, 200 acyclic ledgers, 150 dated ledgers'
def L2(s):  # two accounts: minimal range of prefix sums, exact DP over multisets
    from functools import lru_cache
    vals=sorted(set(s));cnt=tuple(s.count(v) for v in vals);lo_=sum(-v for v in s if v<0)
    best=10**9
    for cap in range(max(map(abs,s)),sum(abs(v) for v in s)+1):
        for st in range(cap+1):
            seen={(cnt)};stk=[(cnt,st)];ok=False;seen=set(stk)
            while stk:
                c,x=stk.pop()
                if not any(c):ok=True;break
                for k,v in enumerate(vals):
                    if c[k] and 0<=x+v<=cap:
                        y=(c[:k]+(c[k]-1,)+c[k+1:],x+v)
                        if y not in seen:seen.add(y);stk.append(y)
            if ok:return cap
@chk('18.18 18.19','3-PARTITION instances solved both ways')
def _():
    yes=no=0
    for _ in range(80):
        B=int(rng.integers(20,40));m=2;lo,hi=B//4+1,(B-1)//2
        while 1:
            a=[int(x) for x in rng.integers(lo,hi+1,5)];z=2*B-sum(a)
            if lo<=z<=hi:a.append(z);break
        part=any(sum(a[i] for i in c)==B for c in it.combinations(range(6),3));L=L2([-B]*2+a);assert (L==B)==part and L>=B;yes+=part;no+=not part
    return f'{yes} solvable and {no} unsolvable instances, minimum funding B0 exactly on the solvable ones'
@chk('18.20 18.21','exact minimum by search and the greedy orbit')
def _():
    for _ in range(80):
        s=[int(x) for x in rng.integers(1,8,int(rng.integers(1,4)))];t=sum(s);neg=[]
        while t:x=int(rng.integers(1,min(t,7)+1));neg.append(-x);t-=x
        al=s+neg;g=math.gcd(*al);P,Q=max(s),max(-x for x in neg);L=L2(al);assert max(P,Q)<=L<=P+Q-g
        # greedy
        x=0;p,q=s[:],[-v for v in neg];pk=0
        while p or q:
            if p and x<Q:x+=p.pop();
            else:
                x-=q.pop();assert x>=0
            pk=max(pk,x)
        assert x==0 and pk<=P+Q-g
    for P in range(1,8):
        for Q in range(1,8):
            g=math.gcd(P,Q)
            if Q//g+P//g<=9: assert L2([P]*(Q//g)+[-Q]*(P//g))==P+Q-g
            x=0;v=set();n=0
            while 1:
                v.add(x);x=x+P if x<Q else x-Q;n+=1
                if x==0:break
            assert v==set(range(0,P+Q-g+1,g)) and n==(P+Q)//g
    return '80 random ledgers; all pairs of sizes up to 7'
@chk('20.1 20.3 21.3 21.4','LP and brute force')
def _():
    e=0
    for _ in range(300):
        T=4;Y=rng.uniform(1,5,T);C=rng.uniform(.2,2,T);D=rng.uniform(0,1,T);K0=2.
        # vars Y,C,J
        A=[];r=[];Ae=[];b=[]
        for t in range(T):
            v=np.zeros(3*T);v[t]=1;v[T+t]=-1;v[2*T+t]=-1;Ae.append(v);b.append(0)
        c=np.r_[np.zeros(2*T),-np.ones(T)];s=lp(c,None,None,np.array(Ae),b,[(0,y) for y in Y]+[(x,None) for x in C]+[(x,None) for x in D]);ok=(Y>=C+D).all();assert ok==(s.status==0)
        if ok:e=max(e,abs(K0-s.fun-D.sum()-(K0+(Y-C-D).sum())))
        n,m=3,4;A=rng.uniform(-.2,1,(m,n));bb=rng.uniform(1,3,m);w=rng.uniform(.2,1,n);G=rng.uniform(0,1,(2,n));d=rng.uniform(.1,1,2);bo=[(0,3)]*n
        W=-lp(-w,A,bb,bo=bo).fun;h=G@np.zeros(n)
        AA=np.vstack([A,np.eye(n),-np.eye(n),-w[None]]);rr=np.r_[bb,np.full(n,3.),np.zeros(n),-W]
        p=lp(np.r_[np.zeros(n),-1],np.vstack([np.c_[AA,np.zeros(len(AA))],np.c_[-G,d]]),np.r_[rr,-h],bo=[(None,None)]*(n+1))
        q=lp(np.r_[rr,-h],Ae=np.vstack([np.c_[AA.T,-G.T],np.r_[np.zeros(len(AA)),d][None]]),be=np.r_[np.zeros(n),1],bo=[(0,None)]*(len(AA)+2));e=max(e,abs(p.fun+q.fun))
        S=4;R=rng.uniform(0,3,(3,S));c=rng.uniform(.1,1,3);CC=lambda X:(c*R[:,X].max(1)).sum() if X else 0
        for X in subs(S): assert abs(sum((-1)**(len(X)-len(Z))*CC(list(Z)) for k in range(len(X)+1) for Z in it.combinations(X,k))-(-1)**(len(X)+1)*(c*R[:,X].min(1)).sum())<1e-9
    assert e<1e-6;return f'300 economies, max error {e:.1e}'
@chk('20.7','audited reports on finite types')
def _():
    c=0
    for _ in range(400):
        n=2;T=list(it.product((0,1),repeat=n));u=rng.normal(size=(len(T),n,2));F=5.;t=rng.normal(size=len(T));t=np.c_[t,-t]
        U=lambda r,i,th:u[T.index(r),i,th]+t[T.index(r),i]
        B=[max(0,max(U(r[:i]+(1-r[i],)+r[i+1:],i,r[i])-U(r,i,r[i]) for r in T)) for i in range(n)]
        for i in range(n):
            for p in (min(1,B[i]/F),):   # audit probability with a fine F on the liar
                for r in T: assert U(r,i,r[i])>=U(r[:i]+(1-r[i],)+r[i+1:],i,r[i])-p*F-1e-9 or p==1
            c+=1
    return f'{c} audit rules'
@chk('22.1 22.2 22.3 22.5','LP on two-stage trees against the closed interval tests')
def _():
    e=0;f=0
    for _ in range(400):
        n=int(rng.integers(2,4));K=3;rho=rng.uniform(.8,1.2,K);s0=rng.uniform(0,4);sk=rng.uniform(-.5,3,K);r0=rng.uniform(0,.8,n);r=rng.uniform(0,2,(K,n));H=rng.uniform(1,4)
        N=1+n+K*n
        def solve(c):
            A=[];b=[];Ae=[];be=[]
            v=np.zeros(N);v[:1+n]=1;Ae.append(v);be.append(s0)
            for k in range(K):
                v=np.zeros(N);v[1+n+k*n:1+2*n+k*n]=1;v[0]=-rho[k];Ae.append(v);be.append(sk[k])
                for i in range(n): v=np.zeros(N);v[1+i]=-1;v[1+n+k*n+i]=-1;A.append(v);b.append(-r[k,i])
            return lp(c,np.array(A),b,np.array(Ae),be,[(0,H)]+[(x,None) for x in r0]+[(0,None)]*(K*n))
        c=np.zeros(N);c[0]=1;s=solve(c)
        def ok(h):
            bk=sk+rho*h;
            if (bk<-1e-12).any() or h>min(H,s0)+1e-12:return False
            X=s0-h;Sx=subs(n);L=[max(max(r[k,A].sum()-bk[k] for k in range(K)),r0[A].sum()) for A in Sx]
            v=-lp(-np.array(L),Ae=np.array([[1. if i in A else 0 for A in Sx] for i in range(n)]),be=np.ones(n),bo=[(0,None)]*len(Sx)).fun
            if n==2:
                l=[max(r0[i],max(r[:,i]-bk)) for i in (0,1)];v2=max(max(r[k].sum()-bk[k] for k in range(K)),sum(l));
                assert (v2<=X+1e-9)==(v<=X+1e-9)
            return v<=X+1e-9
        if s.status!=0:
            assert not any(ok(h) for h in np.linspace(0,min(H,s0),41))
        else:
            f+=1;lo,hi=s.fun,-solve(-c).fun
            assert ok(lo+1e-9) and ok(hi-1e-9) and ok((lo+hi)/2) and (lo<1e-6 or not ok(lo-1e-5)) and (hi>min(H,s0)-1e-6 or not ok(hi+1e-5))
    # multiplier test (22.5): Farkas pair for random signed comparisons
    for _ in range(200):
        n=2;K=2;N=1+n+K*n+0;rho=[1.,.9];s0,sk=rng.uniform(0,3),rng.uniform(-.5,2,K);D=rng.integers(-1,2,(4,n+K*n)).astype(float);r=rng.uniform(-1,1.5,4);H=2.
        Ae=np.zeros((3,N));Ae[0,:3]=1;Ae[1,3:5]=1;Ae[1,0]=-rho[0];Ae[2,5:7]=1;Ae[2,0]=-rho[1]
        p=lp(np.zeros(N),-np.c_[np.zeros(4),D],-r,Ae,np.r_[s0,sk],[(0,H)]+[(0,None)]*(N-1))
        # dual: max lam r - mu s - nu H
        mu=np.zeros((N,3));mu=-Ae.T;M=np.c_[np.r_[np.zeros((1,4)),D.T],mu,np.r_[-1,np.zeros(N-1)][:,None]]
        q=lp(np.r_[-r,s0,sk,H],M,np.zeros(N),bo=[(0,1)]*4+[(None,None)]*3+[(0,None)]);assert (p.status==0)==(q.status==0 and q.fun>=-1e-9)
    return f'400 trees ({f} feasible), 200 signed systems, no disagreement'
@chk('22.7','arithmetic')
def _():
    u=Fr(767608,1000000);assert abs(float(1/u-1)-.302748)<1e-6;return f'full use adds {float(1/u-1):.4%}, doubling needs capacity x {float(2*u):.6f}'
save('results_payment_order_and_reserves')
