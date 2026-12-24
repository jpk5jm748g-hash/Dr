from base import *
from scipy.stats import norm
from scipy.integrate import quad
@chk('23.1 23.2 23.7','fixed points by linear programming, simulated Gaussian losses')
def _():
    er=0;w1=1
    for _ in range(200):
        n=4;A=rng.uniform(0,1,(n,n));np.fill_diagonal(A,0);A*=rng.uniform(.3,.97,n)/A.sum(0);pb=rng.uniform(.5,3,n);a=rng.uniform(0,2,n);w=np.linalg.solve(np.eye(n)-A,np.ones(n));q=(A@w/w).max();assert q<1
        fx=lambda a:lp(-np.ones(n),np.eye(n)-A,a,bo=[(0,x) for x in pb]).x
        a2=np.maximum(a+rng.normal(0,.5,n),0);assert (abs(fx(a)-fx(a2))/w).max()<=(abs(a-a2)/w).max()/(1-q)+1e-9
        S=[(rng.uniform(0,2,n),rng.uniform(.5,3,n)) for _ in range(3)];b=np.max([np.maximum(p-x-A@p,0) for x,p in S],0)
        for x,p in S:
            p_=p.copy()
            for _ in range(5): p_=np.minimum(p,x+b+A@p_)
            assert np.allclose(p_,p)
        for i in range(n):
            if b[i]>1e-6:
                c=b.copy();c[i]-=1e-6;assert any((x+c+A@p<p-1e-9).any() for x,p in S)
        # chance buffer, common shocks
        ep=.05;s=rng.uniform(.1,.5,n);z=s*math.sqrt(2*math.log(n/ep));a0=rng.uniform(1,3,n);b=np.maximum(pb-A@pb-np.maximum(a0-z,0),0);R=rng.uniform(0,1);X=(math.sqrt(R)*rng.normal(size=(4000,1))+math.sqrt(1-R)*rng.normal(size=(4000,n)))*s
        w1=min(w1,(np.maximum(a0-X,0)+b+A@pb>=pb-1e-12).all(1).mean())
        p,pt=rng.uniform(0,1,(2,n))*pb;tot=(abs(p-pt)/w).max()
        for t in range(20):
            At=A*rng.uniform(0,1);x,y=rng.uniform(0,1,(2,n));p,pt=np.minimum(pb,x+At@p),np.minimum(pb,y+At@pt);tot=q*tot+(abs(x-y)/w).max();assert (abs(p-pt)/w).max()<=tot+1e-12
    A0=np.array([[0,1],[0,0]]);A1=np.array([[0,0],[1,0]]);x=np.array([0,1])
    assert (A1@A0@x==x).all() and w1>=.95
    return f'200 networks; worst simulated success rate {w1:.3f} against a target of 0.95'
@chk('23.3 23.5','all policies enumerated on random trees')
def _():
    for _ in range(300):   # robust DP vs. exhaustive history policies, H=3, 3 states, 2 actions
        H=3;nS=3;R=rng.integers(-3,4,(H,nS,2,nS));N={(t,x,a):list(rng.permutation(nS)[:rng.integers(1,3)]) for t in range(H) for x in range(nS) for a in (0,1)};safe=rng.random((H+1,nS))<.85;g=rng.integers(-2,3,nS)
        V=[None]*(H+1);V[H]=[int(g[x]) if safe[H,x] else -10**6 for x in range(nS)]
        for t in range(H-1,-1,-1):V[t]=[max(min(int(R[t,x,a,y])+V[t+1][y] for y in N[t,x,a]) for a in (0,1)) if safe[t,x] else -10**6 for x in range(nS)]
        def best(t,x):  # all history policies: list of worst values
            if not safe[t,x]:return {-10**6}
            if t==H:return {int(g[x])}
            o=set()
            for a in (0,1):
                for c in it.product(*[best(t+1,y) for y in N[t,x,a]]): o.add(min(int(R[t,x,a,y])+v for y,v in zip(N[t,x,a],c)))
            return o
        v=max(best(0,0));assert max(v,-10**5)==max(V[0][0],-10**5)
    # scenario-tree funding: 2 payments among 3 accounts, one binary shock observed between them
    def fr(V): return {a for a in V if not any(b!=a and all(x<=y for x,y in zip(b,a)) for b in V)}
    for _ in range(200):
        n=3;E=[]
        while len(E)<2:
            i,j=rng.integers(0,n,2)
            if i!=j:E.append((int(i),int(j),int(rng.integers(1,4))))
        sh=[tuple(int(x) for x in rng.integers(-2,3,n)) for _ in range(2)]
        def req(plan): # plan: first k, order decided; for each leaf cash requirement
            f,sec=plan;m=[[0]*n for _ in range(2)]
            out=[]
            for l in range(2):
                d=[0]*n;m=[0]*n
                def up():
                    for z in range(n):m[z]=max(m[z],d[z])
                i,j,q=E[f];d[i]+=q;d[j]-=q;up()
                for z in range(n):d[z]-=sh[l][z]
                up();i,j,q=E[1-f];d[i]+=q;d[j]-=q;up();out.append(tuple(m))
            return out
        P=fr({tuple(max(a,b) for a,b in zip(*req((f,0)))) for f in (0,1)});b=tuple(int(x) for x in rng.integers(0,6,n))
        def run(b,f):
            for l in range(2):
                c=list(b);i,j,q=E[f]
                if c[i]<q:return False
                c[i]-=q;c[j]+=q;c=[x+y for x,y in zip(c,sh[l])]
                if min(c)<0:return False
                i,j,q=E[1-f]
                if c[i]<q:return False
            return True
        assert any(run(b,f) for f in (0,1))==any(all(x>=y for x,y in zip(b,p)) for p in P)
    return '300 robust programs and 200 scenario trees, exact'
@chk('23.4 23.6','optimisation over reserve splits and one-dimensional quadrature')
def _():
    e=0
    for n in (2,3,5):
        for _ in range(200):
            R=rng.uniform(0,6);s=rng.uniform(.3,2);r=rng.dirichlet(np.ones(n))*R;assert norm.cdf(r/s).prod()<=norm.cdf(R/n/s)**n+1e-12
        for ep in (.01,.1,.4):
            s=1.3;Rs=n*s*max(0,norm.ppf((1-ep)**(1/n)));assert abs(norm.cdf(Rs/n/s)**n-(1-ep))<1e-9 or Rs==0
        for rho in (0,.3,.7,.95):
            f=lambda R:quad(lambda x:norm.pdf(x)*norm.cdf((R/n-math.sqrt(rho)*x)/math.sqrt(1-rho))**n,-9,9,limit=300)[0]
            X=rng.normal(size=(400000,1));Y=rng.normal(size=(400000,n));Z=math.sqrt(rho)*X+math.sqrt(1-rho)*Y
            for R in (.5,3):
                e=max(e,abs(f(R)-(Z<=R/n).all(1).mean()))
                for _ in range(6):
                    r=rng.dirichlet(np.ones(n))*R;assert (Z<=r).all(1).mean()<=f(R)+4e-3
            # log-concavity in b
            for _ in range(5):
                a,b=rng.uniform(0,3,(2,n));c=(a+b)/2;p=[(Z<=v).all(1).mean() for v in (a,b,c)];assert p[2]>=math.sqrt(p[0]*p[1])-4e-3
    assert e<4e-3;return f'simulated and integrated probabilities differ by at most {e:.1e} (400,000 draws)'
@chk('23.8 23.9','all price regimes enumerated against a fine price grid')
def _():
    mult=0;c=0
    for _ in range(250):
        n=3;A=rng.uniform(0,1,(n,n));np.fill_diagonal(A,0);A*=rng.uniform(.1,.8,n)/A.sum(0);pb=rng.uniform(.5,3,n);a=rng.uniform(0,1.5,n);s=rng.uniform(.1,1.5,n);q0=1.;qf=rng.uniform(.05,.3);lam=rng.uniform(.05,.8)
        def pq(q,a=a):
            p=pb.copy()
            for _ in range(400):
                z=np.minimum(pb,a+A@p+q*s)
                if abs(z-p).max()<1e-14:break
                p=z
            return p
        def F(q,a=a): p=pq(q,a);return max(qf,q0-lam*np.minimum(s,np.maximum(pb-a-A@p,0)/q).sum())
        eq=[]
        for reg in it.product('DSZ',repeat=n):
            D=[i for i in range(n) if reg[i]=='D']
            # p affine in q on D: p_D=a_D+A_DD p_D+A_DN pb_N+q s_D
            M=np.linalg.inv(np.eye(len(D))-A[np.ix_(D,D)]) if D else np.zeros((0,0));N=[i for i in range(n) if i not in D]
            c0=pb.copy();c1=np.zeros(n)
            if D: c0[D]=M@(a[D]+A[np.ix_(D,N)]@pb[N]);c1[D]=M@s[D]
            x0=pb-a-A@c0;x1=-A@c1;S=[i for i in range(n) if reg[i]=='S']
            # q = q0 - lam(sum_D s + sum_S (x0+x1 q)/q)
            k=q0-lam*(s[D].sum()+x1[S].sum());co=[1,-k,lam*x0[S].sum()]
            for q in list(np.roots(co))+[qf]:
                if abs(np.imag(q))>1e-12:continue
                q=float(np.real(q))
                if q<qf-1e-12 or q>q0+1e-12 or q<=0:continue
                if abs(F(q)-q)<1e-9: eq.append(q)
        eq=sorted(eq);eq=[x for i,x in enumerate(eq) if i==0 or x-eq[i-1]>1e-7]
        lo,hi=qf,q0
        for _ in range(3000): lo=F(lo)
        for _ in range(3000): hi=F(hi)
        assert eq and abs(eq[0]-lo)<1e-5 and abs(eq[-1]-hi)<1e-5
        g=np.linspace(qf,q0,300);v=np.array([F(x) for x in g]);sg=np.sign(v-g);assert (np.diff(sg)!=0).sum()<=2*len(eq)+1 and (np.diff(v)>=-1e-9).all()
        mult+=len(eq)>1;c+=1
        # monotone in assets
        a2=a+rng.uniform(0,.5,n);l2=qf
        for _ in range(3000): l2=F(l2,a2)
        assert l2>=lo-1e-9
        H=np.linalg.solve(np.eye(n)-A,s);qm=max(qf,q0-lam*s.sum());L=lam*H.sum()/qm;gg=np.linspace(qm,q0,60);vv=np.array([F(x) for x in gg]);assert (abs(np.diff(vv))<=L*np.diff(gg)+1e-9).all()
        if L<1: assert len(eq)==1
    return f'{c} markets, {mult} with several equilibria; regimes, iteration and grid agree'
@chk('24.5 24.8','LP over lotteries against the price formula; Bayesian LP')
def _():
    e=0
    for _ in range(300):
        k=5;W=np.r_[0,rng.uniform(0,5,k)];L=np.r_[0,rng.uniform(.2,3,k)];B=rng.uniform(.3,3);p=-lp(-W,L[None],[B],np.ones((1,k+1)),[1.],[(0,1)]*(k+1)).fun
        ls=np.r_[0,[(W[i]-W[j])/(L[i]-L[j]) for i in range(k+1) for j in range(i) if L[i]!=L[j]]];q=min(l*B+max(W-l*L) for l in ls if l>=0);e=max(e,abs(p-q));assert W[L<=B].max()<=p+1e-9
    assert e<1e-9;return f'300 menus, max error {e:.1e}'
@chk('24.7','matchings and price lotteries on random graphs')
def _():
    def col(E,n,D):
        # proper D-colouring by alternating paths
        cu=[{} for _ in range(n)];cv=[{} for _ in range(n)]
        for u,v in E:
            a=next(c for c in range(D) if c not in cu[u]);b=next(c for c in range(D) if c not in cv[v])
            if a!=b and a in cv[v]:
                # flip path from v with colours a,b
                path=[];side=1;x=v;c=a
                while 1:
                    M=cv if side else cu
                    if c not in M[x]:break
                    y=M[x][c];path.append((y,x,c) if side else (x,y,c));x=y;side^=1;c=b if c==a else a
                for (p,q,c) in path: cu[p].pop(c,None);cv[q].pop(c,None)
                for (p,q,c) in path:
                    d=b if c==a else a;cu[p][d]=q;cv[q][d]=p
            cu[u][a]=v;cv[v][a]=u
        return cu
    w=9
    for _ in range(300):
        n=4;E=[(u,v) for u in range(n) for v in range(n) if rng.random()<.5]
        if not E:continue
        D=max(max(sum(1 for x in E if x[0]==u) for u in range(n)),max(sum(1 for x in E if x[1]==u) for u in range(n)));C=col(E,n,D);assert sum(len(c) for c in C)==len(E)
        for c in range(D): z=[C[u][c] for u in range(n) if c in C[u]];assert len(z)==len(set(z))
        de=rng.uniform(.1,.6);k=max(1,math.ceil(1/de)-1);pr=[j*(1-de)/k for j in range(1,k+1)];ce=rng.uniform(0,1,len(E));be=ce+(1-ce)*rng.uniform(0,1,len(E));g=np.where(be-ce>=de,be-ce,0)
        EW=sum((be[i]-ce[i])*sum(ce[i]<=p<=be[i] for p in pr)/k for i in range(len(E)))/D
        inc=np.zeros((2*n,len(E)))
        for i,(u,v) in enumerate(E):inc[u,i]=inc[n+v,i]=1
        Ws=-lp(-g,inc,np.ones(2*n),bo=[(0,1)]*len(E)).fun
        assert EW>=Ws/(D*k)-1e-9
        if Ws>0:w=min(w,EW/Ws*D*k)
    return f'300 graphs, smallest ratio to the guarantee {w:.2f}'
@chk('24.9','maximum matchings at random prices')
def _():
    w=9
    def mm(B,S,p,h):  # scalar types on complete or sparse graph
        return None
    for _ in range(200):
        n=4;G=rng.random((n,n))<.6;b=rng.uniform(0,1,n);c=rng.uniform(0,1,n);de=rng.uniform(.1,.9);h=1-math.sqrt(1-de)
        def match(ok,obj=None):
            best=None
            for r in range(n,-1,-1):
                for U in it.combinations(range(n),r):
                    for V in it.permutations(range(n),r):
                        if all(ok[u,v] for u,v in zip(U,V)):
                            val=r if obj is None else sum(obj[u,v] for u,v in zip(U,V))
                            wv=sum(b[u]-c[v] for u,v in zip(U,V))
                            if best is None or val>best[0] or (val==best[0] and wv<best[1]):best=(val,wv)
                if obj is None and best:break
            return best
        g=b[:,None]-c[None];Ws=match(G&(g>=de),g)[0]
        ps=np.sort(np.r_[0,1-h,np.clip(c,0,1-h),np.clip(b-h,0,1-h)]);EW=0
        for x,y in zip(ps,ps[1:]):
            if y>x:p=(x+y)/2;EW+=(y-x)/(1-h)*match(G&(b[:,None]>=p+h)&(c[None]<=p))[1]
        r=(1-math.sqrt(1-de))/(1+math.sqrt(1-de));assert EW>=r*Ws-1e-9
        if Ws>0:w=min(w,EW/Ws/r)
    return f'200 markets with the worst tie-break, smallest ratio to the guarantee {w:.2f}'
save('results_risk_and_trade')
