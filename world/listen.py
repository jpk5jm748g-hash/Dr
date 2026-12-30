"""Attacks on Theorems 79.28 to 79.30 and Table 79.x: what comparison saves, the loudest complaint, fear."""
import numpy as np, itertools
from math import comb
from scipy.optimize import linprog
R=np.random.default_rng(7928)
def say(n,c,b,x=''):print('%-62s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
def cover(n,C,r):
    A=np.zeros((len(C),n))
    for q,D in enumerate(C):A[q,D]=-1
    z=linprog(np.ones(n),A_ub=A,b_ub=-np.array(r),bounds=[(0,None)]*n,method='highs');return z.fun,z.x
# (i),(ii): the best of ALL arrangements that ask (linear program over payments for every list of answers), against the formula
c=b=0;c2=b2=0;worst=0
for _ in range(700):
    m=int(R.integers(2,4));core=int(R.integers(1,4));own=R.random()<.7
    C=[[i for i in range(core) if R.random()<.65] for _ in range(m)];n=core
    for D in C:
        if own or len(D)==0:D.append(n);n+=1
    X=2;P=[(lambda p:np.array([p,1-p]))(R.uniform(.15,.85)) for _ in C]
    gc=[{i:R.normal(0,1,size=X) for i in D} for D in C];g0=R.normal(0,1,size=n)
    G=[min(sum(gc[q][i][x] for i in D) for x in range(X)) for q,D in enumerate(C)]
    E=[sum(P[q][x]*sum(gc[q][i][x] for i in D) for x in range(X)) for q,D in enumerate(C)]
    r=[E[q]-G[q] for q in range(m)];xs=list(itertools.product(range(X),repeat=m));pr={x:np.prod([P[q][x[q]] for q in range(m)]) for x in xs}
    ix={(i,x):k for k,(i,x) in enumerate(itertools.product(range(n),xs))};N=len(ix);cost=np.zeros(N)
    for (i,x),k in ix.items():cost[k]=pr[x]
    A=[];rhs=[];Ae=[];be=[]
    for i in range(n):
        Q=[q for q in range(m) if i in C[q]]
        for know in itertools.product(range(X),repeat=len(Q)):
            row=np.zeros(N);tot=0
            for x in xs:
                if all(x[q]==v for q,v in zip(Q,know)):row[ix[i,x]]-=pr[x];tot+=pr[x]
            A.append(row/tot);rhs.append(g0[i]+sum(gc[q][i][v] for q,v in zip(Q,know)))
    for q,D in enumerate(C):          # circle q, whole, expects the same whatever it answers
        for v in range(1,X):
            row=np.zeros(N)
            for x in xs:
                w=pr[x]/P[q][x[q]]
                if x[q]==v:
                    for i in D:row[ix[i,x]]+=w
                elif x[q]==0:
                    for i in D:row[ix[i,x]]-=w
            Ae.append(row);be.append(0)
    z=linprog(cost,A_ub=np.array(A),b_ub=rhs,A_eq=np.array(Ae),b_eq=be,bounds=[(None,None)]*N,method='highs')
    want=-g0.sum()-sum(E)+cover(n,C,r)[0];c+=1
    if z.status!=0 or z.fun<want-1e-6:b+=1
    c2+=1;b2+=z.status!=0 or abs(z.fun-want)>1e-6;worst+=not own
say('79.28(i) nothing cheaper than the formula',c,b);say('79.28(ii) formula reached',c2,b2,'(%d cases without own members)'%worst)
# payments without the correction: at least the promise in every case, truth in the mean
c3=b3=0
for _ in range(1500):
    m=int(R.integers(2,5));n=int(R.integers(1,6));C=[sorted(R.choice(n,size=int(R.integers(1,n+1)),replace=False)) for q in range(m)];X=3
    P=[R.dirichlet([1]*X) for _ in C];gc=[{i:R.normal(0,1,size=X) for i in D} for D in C]
    s=[sum(gc[q][i] for i in D) for q,D in enumerate(C)];G=[v.min() for v in s];r=[P[q]@s[q]-G[q] for q in range(m)];val,zb=cover(n,C,r)
    w=[sum(zb[i] for i in D)-r[q] for q,D in enumerate(C)];f=[(s[q]-G[q]+w[q])/(r[q]+w[q]) for q in range(m)];ok=all((v>-1e-9).all() for v in f)
    mean=0;S=np.zeros((m,X))
    for x in itertools.product(range(X),repeat=m):
        p=np.prod([P[q][x[q]] for q in range(m)]);z=[zb[i]*np.prod([f[q][x[q]] for q in range(m) if i in C[q]]) for i in range(n)]
        t=[z[i]-sum(gc[q][i][x[q]] for q in range(m) if i in C[q]) for i in range(n)];ok&=min(z)>-1e-9;mean+=p*sum(t)
        for q,D in enumerate(C):S[q,x[q]]+=p/P[q][x[q]]*sum(t[i] for i in D)
    ok&=np.ptp(S,axis=1).max()<1e-7 and abs(mean-(val-sum(P[q]@s[q] for q in range(m))))<1e-7;c3+=1;b3+=not ok
say('79.28(ii) the payments of the proof, no own members needed',c3,b3)
# the construction itself
c=b=0
for _ in range(1500):
    m=int(R.integers(2,5));core=int(R.integers(1,4));C=[[i for i in range(core) if R.random()<.65]+[core+q] for q in range(m)];n=core+m;X=3
    P=[R.dirichlet([1]*X) for _ in C];gc=[{i:R.normal(0,1,size=X) for i in D} for D in C]
    s=[sum(gc[q][i] for i in D) for q,D in enumerate(C)];G=[v.min() for v in s];r=[P[q]@s[q]-G[q] for q in range(m)];val,zb=cover(n,C,r)
    w=[sum(zb[i] for i in D)-r[q] for q,D in enumerate(C)];f=[(s[q]-G[q]+w[q])/(r[q]+w[q]) for q in range(m)];ok=all((v>-1e-9).all() for v in f)
    mean=0;S={}
    for x in itertools.product(range(X),repeat=m):
        p=np.prod([P[q][x[q]] for q in range(m)])
        t=[zb[i]*np.prod([f[q][x[q]] for q in range(m) if i in C[q]])-sum(gc[q][i][x[q]] for q in range(m) if i in C[q]) for i in range(n)]
        for q,D in enumerate(C):
            H=sum(zb[i]*np.prod([f[e][x[e]] for e in range(m) if e!=q and i in C[e]]) for i in D);t[core+q]+=f[q][x[q]]*(r[q]+w[q]-H)
        mean+=p*sum(t)
        for q,D in enumerate(C):S.setdefault((q,x[:q]+x[q+1:]),[]).append(sum(t[i] for i in D))
    ok&=all(max(v)-min(v)<1e-7 for v in S.values());ok&=abs(mean-(val-sum(P[q]@s[q] for q in range(m))))<1e-7;c+=1;b+=not ok
say('79.28(ii) the same with own members, truth in every case',c,b)
# (iii)
c=b=0
for m in range(2,8):
    for h in range(1,m+1):
        T=list(itertools.combinations(range(m),h));C=[[k for k,t in enumerate(T) if q in t] for q in range(m)];c+=1;b+=abs(cover(len(T),C,[1]*m)[0]-m/h)>1e-7
for _ in range(1500):
    m=int(R.integers(2,7));n=int(R.integers(m,12));h=int(R.integers(1,m+1));mem=[R.choice(m,size=int(R.integers(1,h+1)),replace=False) for _ in range(n)];C=[[i for i in range(n) if q in mem[i]] for q in range(m)]
    if min(map(len,C))==0:continue
    r=R.integers(0,9,size=m).astype(float);v=cover(n,C,r)[0];hh=max(map(len,mem));c+=1;b+=v<r.sum()/hh-1e-7 or v<r.max()-1e-7 or v>r.sum()+1e-7 or (hh<=2 and max(max(sum(yy*r) for yy in [np.array(y)]) if all(sum(y[q] for q in M)<=1 for M in mem) else 0 for y in itertools.product((0,.5,1),repeat=m))<v-1e-7)
say('79.28(iii) bounds, equal circles, halves for h=2',c,b)
# 79.29: loudest complaint, F = {|t_i|<=1, sum t = 0}
def proj(v):
    lo,hi=v.min()-2,v.max()+2
    for _ in range(60):
        mu=(lo+hi)/2
        if np.clip(v-mu,-1,1).sum()>0:lo=mu
        else:hi=mu
    return np.clip(v-mu,-1,1)
c=b=0;need=[]
for q in range(120):
    n=int(R.integers(3,8));B=np.array([y for y in itertools.product((0,1),repeat=n) if sum(y)]);r=R.normal(-1.2,.8,size=len(B))-(.0 if q%2 else -.7)
    L=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[-B,np.ones(len(B))],b_ub=-r,A_eq=[[1]*n+[0]],b_eq=[0],bounds=[(-1,1)]*n+[(None,None)],method='highs');La=-L.fun
    D=2*np.sqrt(n);K=int(R.integers(100,3000));eta=D/np.sqrt(n*K);eps=D*np.sqrt(n/K);th=0 if q%3 else .05;t=proj(R.normal(size=n));sm=np.zeros(n);y=np.zeros(len(B));first=None
    for k in range(K):
        s=B@t-r;j=int(np.argmin(s));cand=np.flatnonzero(s<=s[j]+th);j=int(R.choice(cand));sm+=t;y[j]+=1;t=proj(t+eta*B[j])
    y/=K;tb=sm/K;s=(B@tb-r).min();a=y@B
    top=-linprog(-a,A_eq=[[1]*n],b_eq=[0],bounds=[(-1,1)]*n,method='highs').fun-y@r
    c+=1;b+=(s<La-eps-th-1e-6) or (top>La+eps+th+1e-6) or (top<La-1e-6)
    need.append(max(La-s,top-La)/(eps+th))
say('79.29 slack and proof within the bound',c,b,'greatest use of the bound %.2f'%max(need))
# many parties: demands of all pairs, singles and an interval family; 50 parties, no list of groups. Demands r(B)=phi(|B|)+sum a_i with phi convex: loudest = sort
n=50;c=b=0
for q in range(10):
    a=R.normal(0,.3,size=n);size=np.arange(1,n+1);phi=.004*size**2-(.25 if q%2 else .6)*size
    def loud(t):
        v=t-a;o=np.argsort(v);s=np.cumsum(v[o])-phi;j=int(np.argmin(s));return s[j],o[:j+1]
    D=2*np.sqrt(n);K=20000;eta=D/np.sqrt(n*K);t=np.zeros(n);sm=np.zeros(n);w=np.zeros(n);val=0
    for k in range(K):
        s,Bk=loud(t);sm+=t;w[Bk]+=1/K;val+=(t[Bk].sum()-s)/K;e=np.zeros(n);e[Bk]=1;t=proj(t+eta*e)
    s=loud(sm/K)[0];top=-linprog(-w,A_eq=[[1]*n],b_eq=[0],bounds=[(-1,1)]*n,method='highs').fun-val;eps=D*np.sqrt(n/K);c+=1;b+=not(-1e-9<=top-s<=eps+1e-6)
    if q<4:print('   50 parties, 2^50 groups: slack reached %.3f, proved to be at most %.3f, bound on the gap %.3f'%(s,top,eps))
say('79.29 fifty parties',c,b)
# 79.30: fear, against the direct comparison of keeping and breaking
c=b=0
for _ in range(100000):
    q=R.uniform(.05,1);h,p=R.uniform(0,1,2);d=R.uniform(0,.95);gt=R.uniform(0,1);gam=R.uniform(0,3);l=R.uniform(0,2);pi=R.uniform(.01,1)
    br=h+p+d/(1-d)*gt;keep=pi*(h+gt+0+d/(1-d)*gt)+(1-pi)*(-l);brk=pi*(gam+(1-q)*(h+gt+d/(1-d)*gt)+q*(gt-p));f=(gam+(1-pi)/pi*l<=q*br)
    if abs(keep-brk)<1e-9:continue
    c+=1;b+=f!=(keep>brk);sg=q*br-gam
    if sg>0:b+=(pi>l/(l+sg))!=(keep>brk)
say('79.30 fear',c,b)
for d,Rr,sh in((.5,32,9.81),(.75,32,25.61),(.5,40,18.72),(.5,48,38.97),(.75,40,61.10),(.75,48,85.07)):
    s=d/(1-d)*(Rr-25)-(50-Rr);print('   delta %.2f R %d margin %6.1f  faith needed %s  share %.1f'%(d,Rr,s,'%.4f'%(13/(13+s)) if s>0 else 'none enough',sh))
# groups needed: exact chance of a miss
from scipy.stats import binom
def miss(m,p1,p2,d):
    a=binom.pmf(np.arange(m+1),m,p1);e=binom.pmf(np.arange(m+1),m,p2);cum=np.cumsum(a);out=0
    for j in range(m+1):
        k=int(np.floor(j+m*d/2+1e-9));out+=e[j]*cum[min(k,m)]
    return out
c=b=0;mx=0
for m in(20,60,134):
    for d in(.2,.3,.5):
        for p2 in np.arange(0,1-d+1e-9,.05):
            v=miss(m,p2+d,p2,d);c+=1;b+=v>np.exp(-m*d*d/4)+1e-12
            if m==134 and d==.3:mx=max(mx,v)
say('79.31 number of groups',c,b,'134 groups, d=0.3: true chance of a miss at most %.4f'%mx)
