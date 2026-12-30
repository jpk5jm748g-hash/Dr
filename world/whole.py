"""Attacks on Theorems 79.5 and 79.6: the formula against programs that do not use it."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(795)
def say(n,c,b,x=''):print('%-52s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
def world(n):
    g=R.normal(.4,1,size=n);h=R.uniform(0,1.5,size=n);p=np.maximum(0,R.normal(.5,1.2,size=n));d=R.uniform(0,.95)*(R.random()<.85)
    C=R.uniform(0,2,size=(n,n))*(R.random((n,n))<.7);np.fill_diagonal(C,0);return g,h,p,d,C
def arcs(C):
    n=len(C);ar=[(i,j) for i in range(n) for j in range(n) if C[i,j]>0];N=np.zeros((n,len(ar)))
    for k,(i,j) in enumerate(ar):N[i,k]-=1;N[j,k]+=1
    return ar,N
def program(g,h,p,d,C,P=1):
    """largest average common gain >=0 with payments of period P; None if there is none"""
    n=len(g);ar,N=arcs(C);m=len(ar);nv=P*m+1;A=[];b=[]
    w=np.array([d**r for r in range(1,P+1)])/(1-d**P)   # weight of the period s+r, repeated for ever
    for i in range(n):
        r=np.zeros(nv);r[:P*m]=-np.tile(N[i],P)/P;r[-1]=1;A.append(r);b.append(g[i])
        for s in range(P):
            r=np.zeros(nv);r[s*m:s*m+m]=-N[i];A.append(r);b.append(h[i])
            r=np.zeros(nv);r[s*m:s*m+m]-=N[i]
            for q in range(P):
                u=(s+q+1)%P;r[u*m:u*m+m]-=w[q]*N[i]
            A.append(r);b.append(h[i]-p[i]+d/(1-d)*g[i])
    r=linprog(np.r_[np.zeros(P*m),-1],A_ub=np.array(A),b_ub=b,bounds=[(0,C[x]) for x in ar]*P+[(0,None)],method='highs')
    return -r.fun if r.status==0 else None
def formula(g,h,p,d,C):
    n=len(g);k=np.minimum(h,(1-d)*(h-p)+d*g);L=1e9
    for Am in range(1,2**n):
        A=[i for i in range(n) if Am>>i&1];ci=C[np.ix_([j for j in range(n) if j not in A],A)].sum()
        if k[A].sum()+ci<-1e-12:return None
        for m in range(1,len(A)+1):
            for T in itertools.combinations(A,m):L=min(L,(g[list(T)].sum()+sum(k[i] for i in A if i not in T)+ci)/m)
    return L if L>=0 else None
def same(a,b,e=1e-6):
    if a is None or b is None:return (a or 0)<e and (b or 0)<e
    return abs(a-b)<e
c=b=y=0
for _ in range(6000):
    x=world(R.integers(2,6));a=program(*x);f=formula(*x);c+=1;y+=f is not None;b+=not same(a,f)
say('79.5 formula, fixed payments',c,b,'(%d possible)'%y)
c=b=y=0;mx=0
for _ in range(2500):
    x=world(R.integers(2,5));P=int(R.integers(2,6));a=program(*x,P=P);f=formula(*x);c+=1;y+=a is not None
    if not same(a,f):b+=1
say('79.5(ii) payments that change with time',c,b,'(%d possible)'%y)
c=b=0
for _ in range(4000):
    x=world(R.integers(2,6));f=formula(*x);g,h,p,d,C=x;f2=formula(g,h,p,d+(1-d)*R.random(),C);f0=formula(g,h,0*p,0.,C);c+=1
    if (f or 0)>(f2 or 0)+1e-9 or (f or 0)>(f0 or 0)+1e-9:b+=1
    if f0 and f0>1e-3:
        q=np.max(g+p-h)/f0;dd=max(0,1-1/q) if q>0 else 0
        if not same(formula(g,h,p,dd,C),f0):b+=1
say('79.6(i) time and distrust',c,b)
c=b=y=0
for _ in range(4000):
    g,h,p,d,C=world(R.integers(2,6));n=len(g);C=np.full((n,n),1e3);np.fill_diagonal(C,0);f=program(g,h,p,d,C)
    lo=np.maximum(g-h,(1-d)*(g+p-h));need=np.maximum(0,lo).sum();c+=1
    if need>g.sum()+1e-9:ok=f is None
    else:
        a,z=0,max(0,g.sum())+1
        for _ in range(80):
            m=(a+z)/2
            if np.maximum(m,lo).sum()<=g.sum():a=m
            else:z=m
        ok=f is not None and abs(a-f)<1e-6;y+=1
    b+=not ok
say('79.6(ii) how the gain is divided',c,b,'(%d possible)'%y)
C=np.array([[0,9.],[9.,0]])
print('example',[(d,formula(np.array([6.,-2]),np.array([5.,1]),np.array([9.,0]),d,C)) for d in(0,.59,.6,.7,.8,.9)])
print('done')
