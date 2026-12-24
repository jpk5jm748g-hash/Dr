# Search for counterexamples to the theorems of Chapter 68 ("One Ledger") on random finite economies, in exact arithmetic.
# Usage: hunt.py SEED SECONDS. A violation is printed with the economy. Controls drop a hypothesis and must find violations.
import sys,random,itertools,time
from fractions import Fraction as F
seed=int(sys.argv[1]);limit=float(sys.argv[2]);random.seed(seed)
cnt={};bad={}
def ck(name,ok,info=None):
    cnt[name]=cnt.get(name,0)+1
    if not ok:
        bad[name]=bad.get(name,0)+1
        if bad[name]<=2 and not name.startswith('CONTROL'):print('VIOLATION',name,info,flush=True)
class T:pass
def tree(n,depth,pc=.3,maxmoves=5):
    N=[];cntm=[0]
    def go(d,anc):
        i=len(N);x=T();N.append(x);x.id=i;x.anc=anc;x.kids=[]
        if d==0 or (d<depth and random.random()<.15) or cntm[0]>=maxmoves and d<depth:
            x.who=None;x.u=[F(random.randint(-6,6)) for _ in range(n)];x.W=sum(x.u);return i
        if random.random()<pc:
            x.who=-1;k=2;w=[random.randint(1,3) for _ in range(k)];x.pr=[F(a,sum(w)) for a in w]
        else:x.who=random.randrange(n);k=random.choice([2,2,3]);cntm[0]+=1
        for _ in range(k):x.kids.append(go(d-1,anc+[i]))
        return i
    go(depth,[]);return N
def back(N,leaf,mode):  # mode(node,values)->value
    v=[None]*len(N)
    for x in reversed(N):v[x.id]=leaf(x) if x.who is None else mode(x,[v[k] for k in x.kids])
    return v
ev=lambda x,c:sum(p*y for p,y in zip(x.pr,c))
def values(N):return back(N,lambda x:x.W,lambda x,c:ev(x,c) if x.who==-1 else max(c))
def reach(N,s):
    r=[F(0)]*len(N);r[0]=F(1)
    for x in N:
        if x.who is None:continue
        if x.who==-1:
            for p,k in zip(x.pr,x.kids):r[k]=r[x.id]*p
        else:r[x.kids[s[x.id]]]=r[x.id]
    return r
def paths(N,V):  # S_i and L at the leaves
    n=max([len(x.u) for x in N if x.who is None]);S={0:[F(0)]*n};L={0:F(0)}
    for x in N:
        for a,k in enumerate(x.kids):
            S[k]=list(S[x.id]);L[k]=L[x.id]
            if x.who==-1:L[k]+=V[k]-V[x.id]
            else:S[k][x.who]+=V[x.id]-V[k]
    return S,L
def full(n):
    N=tree(n,random.choice([2,3,4]));V=values(N);S,L=paths(N,V)
    mv=[x for x in N if x.who is not None and x.who>=0]
    size=1
    for x in mv:size*=len(x.kids)
    if not mv or size>400:return
    al=[F(random.randint(0,3)) for _ in range(n)];
    if sum(al)==0:al[0]=F(1)
    al=[a/sum(al) for a in al];k=[F(random.randint(-5,5)) for _ in range(n)];k[0]+=V[0]-sum(k)
    lv=[x for x in N if x.who is None];U={x.id:[k[i]-S[x.id][i]+al[i]*L[x.id] for i in range(n)] for x in lv}
    for x in lv:
        ck('68.1 identity',V[0]-x.W==sum(S[x.id])-L[x.id]);ck('68.3(i) balance',sum(U[x.id])==x.W)
    # raw interests: epsilon, tau
    best={x.id:max(range(len(x.kids)),key=lambda a:V[x.kids[a]]) for x in mv}
    eps=[F(0)]*n;tau=[F(0)]*n;Q=[]
    for i in range(n):
        q=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else c[best[x.id]]);Q.append(q)
        hi=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else max(c))
        lo=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else (max(c) if x.who==i else min(c)))
        tau[i]=max(a-b for a,b in zip(hi,lo))
        for x in mv:
            if x.who==i:
                d=[q[c]-V[c] for c in x.kids];eps[i]=max(eps[i],max(d)-min(d))
    more=[back(N,lambda x:0,lambda x,c:max(c)+(x.who==i)) for i in range(n)]
    ne=0
    for ch in itertools.product(*[range(len(x.kids)) for x in mv]):
        s={x.id:c for x,c in zip(mv,ch)};r=reach(N,s);EW=sum(r[x.id]*x.W for x in lv)
        ES=[sum(r[x.id]*S[x.id][i] for x in lv) for i in range(n)];ck('68.1 mean',V[0]-EW==sum(ES))
        eu=[sum(r[x.id]*U[x.id][i] for x in lv) for i in range(n)]
        ck('68.3(ii) claims',all(eu[i]==k[i]-ES[i] for i in range(n)))
        def isne(P):
            for i in range(n):
                g=back(N,lambda x:P(x,i),lambda x,c:ev(x,c) if x.who==-1 else (max(c) if x.who==i else c[s[x.id]]))[0]
                if g>sum(r[x.id]*P(x,i) for x in lv):return False
            return True
        if isne(lambda x,i:U[x.id][i]):ne+=1;ck('68.3(iii) equilibrium is best',EW==V[0],[(x.who,x.kids) for x in N])
        if isne(lambda x,i:x.u[i]):
            for x in mv:
                i=x.who;a=x.kids[s[x.id]];b=2*tau[i]+(more[i][a]+1)*eps[i];z=V[x.id]-V[a]
                if r[x.id]>0:ck('68.8 two forces, on the path',z<=b,(z,b))
                else:ck('CONTROL two forces, off the path',z<=b)
                if r[x.id]>0:ck('CONTROL two forces with factor 1 for tau',z<=b-tau[i])
            Ni=[more[i][0] for i in range(n)]
            ck('68.8 two forces, total',V[0]-EW<=sum(2*Ni[i]*tau[i]+F(Ni[i]*(Ni[i]+1),2)*eps[i] for i in range(n)))
    ck('68.3 an equilibrium exists',ne>0)
    # wrong prices and wrong values
    e=F(random.randint(1,4),2);p=[V[x.id]+(0 if x.who is None else e*F(random.randint(-2,2),2)) for x in N]
    s={x.id:random.randrange(len(x.kids)) for x in mv}
    for x in reversed(mv):
        i=x.who
        def gain(t):  # expected later changes of the price for i from node t on
            y=N[t]
            if y.who is None:return F(0)
            if y.who==-1:return sum(q*(al[i]*(p[c]-p[t])+gain(c)) for q,c in zip(y.pr,y.kids))
            c=y.kids[s[t]];return (p[c]-p[t] if y.who==i else 0)+gain(c)
        g=[p[c]+gain(c) for c in x.kids];s[x.id]=max(range(len(g)),key=lambda a:(g[a],random.random()))
        m=max(len(N[c].anc) for c in range(len(N)) if x.id in N[c].anc)-len(x.anc)-1
        ck('68.12(iii) wrong prices',V[x.id]-V[x.kids[s[x.id]]]<=2*e+4*e*m,(e,m))
    Vh=p;s={x.id:max(range(len(x.kids)),key=lambda a:Vh[x.kids[a]]) for x in mv};r=reach(N,s)
    EW=sum(r[x.id]*x.W for x in lv);NN=back(N,lambda x:0,lambda x,c:max(c)+(x.who>=0))[0]
    ck('68.15 wrong values',V[0]-EW<=2*e*NN and abs(sum(k)-EW-(sum(k)-V[0]))<=2*e*NN)
    # claims that hold in every case
    Z=back(N,lambda x:x.W,lambda x,c:min(c) if x.who==-1 else max(c));S,L=paths(N,Z);k[0]+=Z[0]-sum(k)
    for x in lv:
        ck('68.19 certain claims',L[x.id]>=0 and sum(k)-sum(S[x.id])+L[x.id]==x.W and (sum(S[x.id])>0 or x.W>=Z[0]))
def hidden(n):  # imperfect information, forgetting included, no node twice in a set on one path
    N=tree(n,random.choice([2,3,4]),pc=.35,maxmoves=6);V=values(N);mv=[x for x in N if x.who is not None and x.who>=0];lv=[x for x in N if x.who is None]
    if not mv:return
    I=[]
    for x in mv:
        c=[J for J in I if J[0].who==x.who and len(J[0].kids)==len(x.kids) and not any(y.id in x.anc for y in J)]
        if c and random.random()<.7:random.choice(c).append(x)
        else:I.append([x])
    size=1
    for J in I:size*=len(J[0].kids)
    if size>250:return
    best={x.id:max(range(len(x.kids)),key=lambda a:V[x.kids[a]]) for x in mv};cost={}
    for i in range(n):
        q=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else c[best[x.id]])
        hi=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else max(c));lo=back(N,lambda x:x.u[i],lambda x,c:ev(x,c) if x.who==-1 else min(c))
        for x in mv:
            if x.who==i:
                d=[q[c]-V[c] for c in x.kids];cost[x.id]=(max(hi[c]-lo[c] for c in x.kids),max(d)-min(d))
    acts=[range(len(J[0].kids)) for J in I];pay={}
    for ch in itertools.product(*acts):
        s={x.id:c for J,c in zip(I,ch) for x in J};r=reach(N,s);pay[ch]=(r,[sum(r[x.id]*x.u[i] for x in lv) for i in range(n)])
    for ch,(r,eu) in pay.items():
        ok=True
        for i in range(n):
            own=[j for j,J in enumerate(I) if J[0].who==i]
            for dv in itertools.product(*[acts[j] for j in own]):
                c2=list(ch)
                for j,a in zip(own,dv):c2[j]=a
                if pay[tuple(c2)][1][i]>eu[i]:ok=False;break
            if not ok:break
        if not ok:continue
        loss=V[0]-sum(r[x.id]*x.W for x in lv);b=b1=F(0)
        for J in I:
            w=sum(r[x.id] for x in J)
            if w==0:continue
            nu=sum(r[x.id]*V[x.id] for x in J)-max(sum(r[x.id]*V[x.kids[a]] for x in J) for a in range(len(J[0].kids)))
            t=sum(r[x.id]*cost[x.id][0] for x in J);e=sum(r[x.id]*cost[x.id][1] for x in J);b+=nu+2*t+e;b1+=2*t+e
        ck('68.9 three forces',loss<=b,(loss,b));ck('CONTROL three forces without the price of not seeing',loss<=b1)
def order(n):  # chance first, then agents in a fixed order, each sees some of what happened
    m=random.choice([2,3]);once=m<=n and random.random()<.6;who=random.sample(range(n),m) if once else [random.randrange(n) for _ in range(m)]
    K=random.choice([1,2,3]);w=[random.randint(1,3) for _ in range(K)];pr=[F(a,sum(w)) for a in w];A=[random.choice([2,2,3]) if m==2 else 2 for _ in range(m)]
    W={(z,)+x:F(random.randint(-9,9)) for z in range(K) for x in itertools.product(*map(range,A))}
    sees=[[j for j in range(t) if random.random()<.4] for t in range(m)];knows=random.random()<.7
    V={}
    for t in range(m,-1,-1):
        for z in range(K):
            for x in itertools.product(*map(range,A[:t])):V[(z,)+x]=W[(z,)+x] if t==m else max(V[(z,)+x+(a,)] for a in range(A[t]))
    V0=sum(p*V[(z,)] for z,p in enumerate(pr))
    inf=[sorted({((z if knows else 0),)+tuple(x[j] for j in sees[t]) for z in range(K) for x in itertools.product(*map(range,A[:t]))}) for t in range(m)]
    slots=[(t,o) for t in range(m) for o in inf[t]];size=1
    for t,o in slots:size*=A[t]
    if size>600:return
    # his own two moves must not be confused: different positions t are different sets, so this holds
    prof=list(itertools.product(*[range(A[t]) for t,o in slots]));res={}
    for ch in prof:
        s=dict(zip(slots,ch));ES=[F(0)]*n;EW=F(0);on={}
        for z,p in enumerate(pr):
            h=(z,)
            for t in range(m):
                o=((z if knows else 0),)+tuple(h[1+j] for j in sees[t]);a=s[(t,o)];ES[who[t]]+=p*(V[h]-V[h+(a,)]);on.setdefault((t,o),[]).append((p,h));h+=(a,)
            EW+=p*W[h]
        res[ch]=(ES,EW,on);ck('68.10(i) identity',V0-EW==sum(ES))
    ne=0
    for ch in prof:
        ES,EW,on=res[ch];ok=True
        for i in set(who):
            own=[j for j,(t,o) in enumerate(slots) if who[t]==i]
            for dv in itertools.product(*[range(A[slots[j][0]]) for j in own]):
                c=list(ch)
                for j,a in zip(own,dv):c[j]=a
                if res[tuple(c)][0][i]<ES[i]:ok=False;break
            if not ok:break
        if not ok:continue
        ne+=1
        if knows or K==1:ck('68.10(ii) order in the books',EW==V0,(who,sees,W))
        else:ck('CONTROL order, chance not known',EW==V0)
        if once:
            nu=sum(sum(p*V[h] for p,h in l)-max(sum(p*V[h+(a,)] for p,h in l) for a in range(A[t])) for (t,o),l in on.items())
            ck('68.10(iii) loss equals the price of not seeing',V0-EW==nu,(who,sees))
    if knows or K==1:ck('68.10(ii) existence',ne>0)
def money():
    n=random.choice([3,4]);cap=[[random.randint(0,4) if i!=j and random.random()<.6 else 0 for j in range(n)] for i in range(n)];x=[random.randint(-5,5) for _ in range(n)]
    c=lambda A:sum(cap[i][j] for i in range(n) for j in A if i not in A);sub=[A for k in range(1,n+1) for A in itertools.combinations(range(n),k)]
    test=all(sum(x[i] for i in A)<=c(A) for A in sub)
    C=[[0]*(n+2) for _ in range(n+2)]
    for i in range(n):
        for j in range(n):C[i][j]=cap[i][j]
        C[n][i]=max(-x[i],0);C[i][n+1]=max(x[i],0)
    f=0
    while 1:
        pa={n:None};q=[n]
        for u in q:
            for v in range(n+2):
                if v not in pa and C[u][v]>0:pa[v]=u;q.append(v)
        if n+1 not in pa:break
        v=n+1;b=99
        while pa[v] is not None:b=min(b,C[pa[v]][v]);v=pa[v]
        v=n+1
        while pa[v] is not None:C[pa[v]][v]-=b;C[v][pa[v]]+=b;v=pa[v]
        f+=b
    ck('68.13 compensation through links',test==(f==sum(max(a,0) for a in x)),(cap,x))
    # control: limits that do not come from links
    x=[random.randint(-3,3) for _ in range(3)];d={A:random.randint(0,3) for k in (1,2) for A in itertools.combinations(range(3),k)};d[(0,1,2)]=0
    if all(sum(x[i] for i in A)<=d[A] for A in d):
        ck('CONTROL compensation, limits not from links',any(all(sum(y[i] for i in A)<=d[A] for A in d) for a in range(x[0],4) for b in range(x[1],4) for y in [(a,b,-a-b)] if y[2]>=x[2]))
def prices():
    n=random.choice([2,3,4,5]);g=[F(random.randint(1,9),random.randint(1,4)) for _ in range(n)];a=[F(random.randint(-9,9)) for _ in range(n)];ga=max(g)
    def best(J,q):  # largest sum of a q - g q^2/2 over J with total q
        p=(sum(a[j]/g[j] for j in J)-q)/sum(1/g[j] for j in J);z=[(a[j]-p)/g[j] for j in J];return sum(a[j]*y-g[j]*y*y/2 for j,y in zip(J,z)),p,z
    V0,p,qs=best(range(n),F(0));v=lambda i,q:a[i]*q-g[i]*q*q/2;pi=[v(i,qs[i])-p*qs[i] for i in range(n)]
    for i in range(n):
        o=[j for j in range(n) if j!=i];q=F(random.randint(-20,20),3);s=V0-v(i,q)-best(o,-q)[0];d=s-(pi[i]-(v(i,q)-p*q))
        ck('68.11 prices keep the ledger',0<=d<=ga*(q-qs[i])**2/(2*(n-1)),(n,g,a,q));M=V0-best(o,F(0))[0];ck('68.31(ii) shares',0<=M-pi[i]<=ga*qs[i]**2/(2*(n-1)))
    for k in range(1,n):
        for J in itertools.combinations(range(n),k):ck('68.31 no group leaves',best(J,F(0))[0]<=sum(pi[j] for j in J))
def levy():
    k=random.choice([1,2,3,4]);x=[F(0)];y=[F(0)];sl=sorted([F(random.randint(0,9),2) for _ in range(k)],reverse=True)
    if sl[0]==0:return
    base=random.choice([F(0),F(random.randint(0,6))]);y=[base]
    for m in sl:  # from the highest price downwards demand rises, concave in the price: slope falls towards low prices
        d=F(random.randint(1,4));x.append(x[-1]+d);y.append(y[-1]+m*d)
    area=sum((x[i+1]-x[i])*(y[i]+y[i+1])/2 for i in range(k));h=x[-1];top=F(0)
    for i in range(k):  # levy t=h-x' where x' is the distance below the choke price
        A,B=x[i],x[i+1];m=(y[i+1]-y[i])/(B-A);c=[A,B]
        # (h-z)(y_i+m(z-A)) with h=x[-1]
        if m>0:
            z=(h+A-y[i]/m)/2
            if A<z<B:c.append(z)
        top=max(top,max((h-z)*(y[i]+m*(z-A)) for z in c))
    ck('What a levy can pay: at least one half',2*top>=area,(x,y))
t0=time.time()
while time.time()-t0<limit:
    full(random.choice([1,2,3]));hidden(random.choice([1,2,3]));order(random.choice([2,3]))
    for _ in range(5):money();prices();levy()
print('seed',seed)
for k in sorted(cnt):print(f'{k}: {cnt[k]} cases, {bad.get(k,0)} violations')
real=sum(v for k,v in bad.items() if not k.startswith('CONTROL'));print('TOTAL violations of theorems',real)
sys.exit(real>0)
