"""Attacks on Theorems 79.24 to 79.27: overlapping circles, circles that cheat, alliances of any kind, secret answers."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(7924)
def say(n,c,b,x=''):print('%-56s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
# 79.24(i): random overlapping circles, sharing inside circles by their own news
c=b=0
for _ in range(1500):
    n=int(R.integers(2,6));nc=int(R.integers(1,4));C=[sorted(R.choice(n,size=int(R.integers(2,min(n,3)+1)),replace=False)) for _ in range(nc)];g0=R.normal(0,1,size=n);X=2
    gc=[{i:R.normal(0,1,size=X) for i in D} for D in C];S=R.normal(0,1,size=n)
    comp=list(range(n))
    for _ in range(n):
        for D in C:
            m=min(comp[i] for i in D)
            for i in D:comp[i]=m
    idx={};k=0
    for q,D in enumerate(C):
        for i in D:
            for x in range(X):idx[q,i,x]=k;k+=1
    A=[];rhs=[];Ae=[];be=[]
    for q,D in enumerate(C):
        for x in range(X):
            r=np.zeros(k+1)
            for i in D:r[idx[q,i,x]]=1
            Ae.append(r);be.append(0)
    for i in range(n):
        Q=[q for q in range(nc) if i in C[q]]
        for xs in itertools.product(range(X),repeat=len(Q)):
            r=np.zeros(k+1);r[-1]=1;v=g0[i]+S[i]
            for q,x in zip(Q,xs):r[idx[q,i,x]]-=1;v+=gc[q][i][x]
            A.append(r);rhs.append(v)
    z=linprog(np.r_[np.zeros(k),-1],A_ub=np.array(A),b_ub=rhs,A_eq=np.array(Ae),b_eq=be,bounds=[(None,None)]*(k+1),method='highs')
    want=min((sum(S[i]+g0[i] for i in range(n) if comp[i]==K)+sum(min(sum(gc[q][i][x] for i in C[q]) for x in range(X)) for q in range(nc) if comp[C[q][0]]==K))/comp.count(K) for K in set(comp))
    c+=1;b+=z.status!=0 or abs(-z.fun-want)>1e-6
say('79.24(i) linked circles act as one',c,b)
# 79.24(iii): the least mean that outsiders have to give for the promise 0, if they ask
Rp=list(itertools.product((0,1),repeat=2));nv=12;ix=lambda i,x:3*Rp.index(x)+i;A=[];rhs=[]
loss=lambda x:-(x[0]+x[1])
def row(d):
    r=np.zeros(nv)
    for (i,x),v in d.items():r[ix(i,x)]+=v
    return r
for x in Rp:A.append(row({(1,x):-1}));rhs.append(loss(x))
for a in(0,1):
    A.append(row({(0,(a,0)):-.5,(0,(a,1)):-.5}));rhs.append(0);A.append(row({(2,(0,a)):-.5,(2,(1,a)):-.5}));rhs.append(0)
for a in(0,1):  # each circle plots as one, for each answer of the other
    A.append(row({(0,(1-0,a)):1,(1,(1,a)):1,(0,(0,a)):-1,(1,(0,a)):-1}));rhs.append(0);A.append(-A[-1]);rhs.append(0)
    A.append(row({(1,(a,1)):1,(2,(a,1)):1,(1,(a,0)):-1,(2,(a,0)):-1}));rhs.append(0);A.append(-A[-1]);rhs.append(0)
z=linprog(np.ones(nv)/4,A_ub=np.array(A),b_ub=rhs,bounds=[(-50,50)]*nv,method='highs');print('79.24(iii) least gift: without asking 2, with asking %.6f'%z.fun,flush=True)
# 79.25
c=b=0
for _ in range(2500):
    n=int(R.integers(2,6));V=int(R.integers(1,5));g=R.normal(0,1,size=(V,n));S=R.normal(.3,1,size=n);ka=R.uniform(0,1.5,size=n)*(R.random(n)<.7)
    A=[];rhs=[];Ae=[];be=[]
    for v in range(V):
        r=np.zeros(V*n+1);r[v*n:v*n+n]=1;Ae.append(r);be.append(0)
        for i in range(n):r=np.zeros(V*n+1);r[v*n+i]=-1;r[-1]=1;A.append(r);rhs.append(S[i]+g[v,i])
    z=linprog(np.r_[np.zeros(V*n),-1],A_ub=np.array(A),b_ub=rhs,A_eq=np.array(Ae),b_eq=be,bounds=[(-ka[i],None) for _ in range(V) for i in range(n)]+[(None,None)],method='highs')
    want=min((S[list(D)].sum()+g[:,list(D)].sum(1).min()+sum(ka[i] for i in range(n) if i not in D))/len(D) for k in range(1,n+1) for D in itertools.combinations(range(n),k));c+=1;b+=z.status!=0 or abs(-z.fun-want)>1e-6
say('79.25(i) trust inside a circle',c,b)
# 79.26
def divisions(P):
    if not P:yield [];return
    a,rest=P[0],P[1:]
    for D in divisions(rest):yield [('s',a)]+D
    for j in range(len(rest)):
        for D in divisions(rest[:j]+rest[j+1:]):yield [('p',a,rest[j])]+D
    for k in range(2,len(rest)+1,2):
        for Q in itertools.permutations(rest,k):
            if Q[0]>Q[-1]:continue
            for D in divisions([x for x in rest if x not in Q]):yield [('r',a)+Q]+D
c=b=y=ring=0
for _ in range(2500):
    n=int(R.integers(2,7));r1=R.normal(-1,.7,size=n);r2=R.normal(-.55,.7,size=(n,n));r2=np.triu(r2,1)+np.triu(r2,1).T
    A=[-np.eye(n)[i] for i in range(n)]+[-(np.eye(n)[i]+np.eye(n)[j]) for i in range(n) for j in range(i)];rhs=[-r1[i] for i in range(n)]+[-r2[i,j] for i in range(n) for j in range(i)]
    z=linprog(np.ones(n),A_ub=np.array(A),b_ub=rhs,bounds=[(None,None)]*n,method='highs')
    best=-1e9;arg=None
    for D in divisions(list(range(n))):
        v=0
        for d in D:v+=r1[d[1]] if d[0]=='s' else r2[d[1],d[2]] if d[0]=='p' else .5*sum(r2[d[1:][k],d[1:][(k+1)%(len(d)-1)]] for k in range(len(d)-1))
        if v>best:best=v;arg=D
    c+=1;y+=z.fun<=0;ring+=any(d[0]=='r' for d in arg);b+=abs(z.fun-best)>1e-7
say('79.26(ii) persons, pairs and odd rings',c,b,'(%d possible, a ring decides in %d)'%(y,ring))
c=b=few=0
for _ in range(1500):
    n=int(R.integers(2,6));C=R.uniform(0,1,size=(n,n))*(R.random((n,n))<.6);np.fill_diagonal(C,0);ar=[(i,j) for i in range(n) for j in range(n) if C[i,j]>0]
    if not ar:continue
    Bs=[B for k in range(1,n) for B in itertools.combinations(range(n),k)];rB=R.normal(-.3,.6,size=len(Bs));N=np.zeros((n,len(ar)))
    for k,(i,j) in enumerate(ar):N[i,k]-=1;N[j,k]+=1
    A=np.array([np.r_[-N[list(B)].sum(0),1] for B in Bs]);z=linprog(np.r_[np.zeros(len(ar)),-1],A_ub=A,b_ub=-rB,bounds=[(0,C[x]) for x in ar]+[(None,None)],method='highs-ds');w=-z.ineqlin.marginals;a=np.array([sum(w[k] for k,B in enumerate(Bs) if i in B) for i in range(n)])
    a[a<1e-9]=0;a=np.round(a,9);cut=0;lv=sorted(set(a)|{0.})
    for lo,hi in zip(lv,lv[1:]):
        In=[i for i in range(n) if a[i]>lo+1e-10];cut+=(hi-lo)*C[np.ix_([j for j in range(n) if j not in In],In)].sum()
    arcs=sum(C[i,j]*max(0,a[j]-a[i]) for i,j in ar)
    c+=1;b+=abs((cut-(w*rB).sum())-(-z.fun))>1e-6 or abs(arcs-cut)>1e-6
    sup=[k for k in range(len(Bs)) if w[k]>1e-9]
    if len(sup)>n:
        # the solver names more than n groups: are n of them enough?
        few+=1;ok=False
        for Q in itertools.combinations(sup,n):
            zz=linprog(np.r_[np.zeros(len(ar)),-1],A_ub=A[list(Q)],b_ub=-rB[list(Q)],bounds=[(0,C[x]) for x in ar]+[(None,None)],method='highs')
            if zz.status==0 and abs(zz.fun-z.fun)<1e-7:ok=True;break
        b+=not ok
say('79.26(i) weights, at most n groups',c,b,'(in %d the solver named more, n of them are enough)'%few)
# 79.27: wheels
c=b=0
for _ in range(300):
    M=int(R.integers(2,7));q=R.integers(2,4,size=3);rack=np.arange(M*q.prod()).reshape((M,)+tuple(q));ans=[int(R.integers(x)) for x in q];others=int(R.integers(0,50));seen=set()
    for u in range(M):
        T=np.roll(rack,-(u+others),axis=0)
        for ax,a in enumerate(ans):T=np.roll(T,-a,axis=ax+1)
        pos=np.unravel_index(T[0,0,0,0],rack.shape);seen.add(pos[0]);b+=list(pos[1:])!=ans;c+=1
    b+=len(seen)!=M
say('79.27 wheels',c,b)
print('done')
