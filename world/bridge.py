"""Attacks on Chapter 79: every formula against a linear program that does not use it."""
import numpy as np, itertools, sys
from scipy.optimize import linprog
R=np.random.default_rng(79)
def say(n,c,b,x=''):print('%-46s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
def lp(c,A,b,Ae=None,be=None,bd=None):
    r=linprog(c,A_ub=A,b_ub=b,A_eq=Ae,b_eq=be,bounds=bd,method='highs');return r if r.status==0 else None
# 79.1 random concave (min of linear) requirements over a polytope: at most m+1 weights, price bound
b=c=0
for _ in range(3000):
    m=R.integers(1,5);n=R.integers(m+1,14);A=R.normal(size=(n,m));d=R.normal(size=n)
    # max l : A x + d >= l, x in [-1,1]^m
    f=lambda idx,e=0:-lp(np.r_[np.zeros(m),-1],np.c_[-A[idx],np.ones(len(idx))],d[idx]+(e[idx] if not np.isscalar(e) else 0),bd=[(-1,1)]*m+[(None,None)]).fun
    al=np.arange(n);L=f(al);r=lp(np.r_[np.zeros(m),-1],np.c_[-A,np.ones(n)],d,bd=[(-1,1)]*m+[(None,None)])
    w=-r.ineqlin.marginals;S=np.where(w>1e-9)[0];c+=1
    val=np.abs(w@A).sum()+w@d
    e=R.normal(size=n)*.3
    if abs(w.sum()-1)>1e-7 or len(S)>m+1 or abs(val-L)>1e-7 or abs(f(S)-L)>1e-7 or f(al,e)>L+w@e+1e-7:b+=1
say('79.1 few requirements, weights, prices',c,b)
# 79.2(ii) sure gain = distance from the nearest probability
b=c=0
for _ in range(3000):
    J=R.integers(1,5);n=R.integers(2,9);X=R.normal(size=(n,J));q=R.normal(size=J)*.7;D=X-q
    g=-lp(np.r_[np.zeros(J),-1],np.c_[-D,np.ones(n)],np.zeros(n),bd=[(-1,1)]*J+[(None,None)]).fun
    # min sum s, s>=|pi D|
    r=lp(np.r_[np.zeros(n),np.ones(J)],np.r_[np.c_[D.T,-np.eye(J)],np.c_[-D.T,-np.eye(J)]],np.zeros(2*J),np.r_[np.ones(n),np.zeros(J)][None],[1],[(0,None)]*(n+J));c+=1
    if abs(g-r.fun)>1e-7 or (r.x[:n]>1e-9).sum()>J+1:b+=1
say('79.2(ii) worth of mistaken beliefs',c,b)
# 79.2(iv)
b=c=0
for _ in range(3000):
    n=R.integers(2,7);V=R.uniform(1,10);W=R.uniform(0,2*V/n,size=n)
    g=-lp(np.r_[np.zeros(n),-1],np.c_[-np.eye(n),np.ones(n)],-W,np.r_[np.ones(n),0][None],[V],[(0,None)]*n+[(None,None)]).fun;c+=1
    if V>=W.sum() and abs(g-(V-W.sum())/n)>1e-8 or V<W.sum() and g>=0:b+=1
say('79.2(iv) peace',c,b)
# 79.2(v)
b=c=yes=0
for _ in range(1500):
    n=R.integers(2,5);G=[S for k in range(2,n+1) for S in itertools.combinations(range(n),k)];v=np.array([R.uniform(0,len(S)) for S in G]);V=R.uniform(.5,1.3)*n*.8
    M=np.array([[1. if i in S else 0. for i in range(n)] for S in G])
    ex=lp(np.zeros(n),-M,-v,np.ones(n)[None],[V],[(0,None)]*n) is not None
    mx=-lp(-v,M.T,np.ones(n),bd=[(0,None)]*len(G)).fun;c+=1;yes+=ex
    if abs(mx-V)>1e-7 and ex!=(mx<=V):b+=1
say('79.2(v) shares and covers',c,b,'(%d exist)'%yes)
# 79.2(i) and 79.5: cut formula against a program, several plans
b=c=0
for _ in range(1500):
    n=R.integers(2,6);best=-1e9;bc=-1e9
    for a in range(3):
        g=R.normal(size=n);h=R.uniform(-.3,1.5,size=n);C=R.uniform(0,1,size=(n,n))*(R.random((n,n))<.6);np.fill_diagonal(C,0)
        ar=[(i,j) for i in range(n) for j in range(n) if C[i,j]>0];N=np.zeros((n,len(ar)))
        for k,(i,j) in enumerate(ar):N[i,k]-=1;N[j,k]+=1
        r=lp(np.r_[np.zeros(len(ar)),-1],np.r_[np.c_[-N,np.ones(n)],np.c_[-N,np.zeros(n)]],np.r_[g,h],bd=[(0,C[x]) for x in ar]+[(None,None)])
        cut=1e9;cash=True
        for Am in range(1,2**n):
            A=[i for i in range(n) if Am>>i&1];ci=sum(C[j,i] for i in A for j in range(n) if j not in A)
            if h[A].sum()+ci<-1e-12:cash=False
            for k in range(1,len(A)+1):
                for T in itertools.combinations(A,k):
                    cut=min(cut,(g[list(T)].sum()+sum(h[i] for i in A if i not in T)+ci)/k)
        c+=1
        if (r is not None)!=cash or cash and abs(-r.fun-cut)>1e-7:b+=1
        if cash:best=max(best,-r.fun);bc=max(bc,cut)
    if abs(best-bc)>1e-6:b+=1
say('79.2(i), 79.5 groups',c,b)
# 79.3 lots over plans with limited payments: duality, zero weights, at most n plans
b=c=lot=0
for _ in range(1500):
    n=R.integers(2,6);P=R.integers(2,8);g=R.normal(size=(P,n))*2;cap=R.uniform(0,.8,size=P)
    # payments within a plan: sum zero, |t_i|<=cap. variables p_a, s_ai=p_a t_ai, l
    nv=P+P*n+1;c0=np.zeros(nv);c0[-1]=-1;A=[];bb=[]
    for i in range(n):
        r=np.zeros(nv);r[:P]=-g[:,i];r[[P+a*n+i for a in range(P)]]=-1;r[-1]=1;A.append(r);bb.append(0)
    for a in range(P):
        for i in range(n):
            for s in(1,-1):r=np.zeros(nv);r[P+a*n+i]=s;r[a]=-cap[a];A.append(r);bb.append(0)
    Ae=[np.r_[np.ones(P),np.zeros(P*n+1)]];be=[1]
    for a in range(P):r=np.zeros(nv);r[P+a*n:P+a*n+n]=1;Ae.append(r);be.append(0)
    r=lp(c0,np.array(A),np.array(bb),np.array(Ae),be,[(0,None)]*P+[(None,None)]*(P*n+1));L=-r.fun;w=-r.ineqlin.marginals[:n]
    def sup(a): # max w.t, sum t=0, |t|<=cap
        z=np.sort(w)[::-1];k=n//2;return cap[a]*(z[:k].sum()-z[n-k:].sum())
    val=max(w@g[a]+sup(a) for a in range(P));eq=max(g[a].sum() for a in range(P))/n;c+=1
    if abs(w.sum()-1)>1e-7 or w.min()<-1e-9 or abs(val-L)>1e-6 or L>eq+1e-8 or (r.x[:P]>1e-7).sum()>n:b+=1
    lot+=(r.x[:P]>1e-7).sum()>1
say('79.3 Rawls and Bentham',c,b,'(%d need a lot)'%lot)
# 79.4
n=2000000;k=4;a=R.random((n,k));e=R.normal(size=(n,k));ga=(a*e).sum(1)+np.abs(R.normal(size=n));s=e.sum(1)-ga
say('79.4 what comes back',n,int((s>((1-a)*e).sum(1)+1e-9).sum()))
print('done')
