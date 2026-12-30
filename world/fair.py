"""Attacks on Theorems 79.7 (one fairest division) and 79.8 (alliances)."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(797)
def say(n,c,b,x=''):print('%-52s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
def arcs(C):
    n=len(C);ar=[(i,j) for i in range(n) for j in range(n) if C[i,j]>0];N=np.zeros((n,len(ar)))
    for k,(i,j) in enumerate(ar):N[i,k]-=1;N[j,k]+=1
    return ar,N
def subs(A):
    for m in range(len(A)+1):yield from itertools.combinations(A,m)
def lowest(g,k,N,cap,m):
    """greatest possible sum of the m smallest gains, by a linear program"""
    n,a=N.shape;c=np.r_[np.zeros(a),-m,np.ones(n)]          # flows, s, u
    A=np.r_[np.c_[-N,np.ones(n),-np.eye(n)],np.c_[-N,np.zeros((n,n+1))],np.c_[-N,np.zeros((n,n+1))]]
    r=linprog(c,A_ub=A,b_ub=np.r_[g,k,g],bounds=[(0,x) for x in cap]+[(None,None)]+[(0,None)]*n,method='highs')
    return -r.fun if r.status==0 else None
c=b=nt=st=0
while c<700:
    n=int(R.integers(2,6));g=R.normal(.6,1.2,size=n);h=R.uniform(0,2,size=n);p=np.maximum(0,R.normal(.3,1,size=n));d=R.uniform(0,.95)
    C=R.uniform(0,1.2,size=(n,n))*(R.random((n,n))<.6);np.fill_diagonal(C,0);k=np.minimum(h,(1-d)*(h-p)+d*g)
    ar,N=arcs(C);cap=[C[x] for x in ar]
    if not ar:continue
    best=[lowest(g,k,N,cap,m) for m in range(1,n+1)]
    if best[0] is None:continue
    c+=1
    # one division reaches all of these at once: gains y with increasing order given by the differences
    a=N.shape[1];ok=True
    diff=np.diff(np.r_[0,best]);ok&=bool(np.all(np.diff(diff)>=-1e-7));nt+=diff[-1]-diff[0]>1e-6
    # program: a point whose m lowest gains sum to best[m] for all m together (one u-block for each m)
    nv=a+n*(n+1);rows=[];rhs=[]
    for i in range(n):
        for x in (g[i],k[i]):
            r=np.zeros(nv);r[:a]=-N[i];rows.append(r);rhs.append(x)
    for m in range(1,n+1):
        o=a+(m-1)*(n+1);r=np.zeros(nv);r[o]=-m;r[o+1:o+1+n]=1;rows.append(r);rhs.append(-best[m-1]+1e-7)
        for i in range(n):
            r=np.zeros(nv);r[:a]=-N[i];r[o]=1;r[o+1+i]=-1;rows.append(r);rhs.append(g[i])
    bd=[(0,x) for x in cap]+([(None,None)]+[(0,None)]*n)*n
    r=linprog(np.zeros(nv),A_ub=np.array(rows),b_ub=rhs,bounds=bd,method='highs');ok&=r.status==0
    if r.status==0:
        y=g+N@r.x[:a];ok&=np.abs(np.sort(y)-diff).max()<1e-5
        # (iii): the groups of every level
        for s in y:
            T=[i for i in range(n) if y[i]<=s+1e-5];rest=[i for i in range(n) if i not in T];w=1e9
            for X in subs(rest):
                A=T+list(X);w=min(w,g[T].sum()+k[list(X)].sum()+sum(C[j,i] for i in A for j in range(n) if j not in A))
            ok&=abs(w-y[T].sum())<1e-4
    # (iv)
    l=g.sum()/n;steps=0;last=n
    while True:
        steps+=1;z=(1e9,)
        for A in subs(range(n)):
            ci=sum(C[j,i] for i in A for j in range(n) if j not in A)
            for T in subs(A):
                f=g[list(T)].sum()+sum(k[i] for i in A if i not in T)+ci
                if f-l*len(T)<z[0]-1e-12:z=(f-l*len(T),f,len(T))
        if z[0]>-1e-9:break
        ok&=0<z[2]<last;last=z[2];l=z[1]/z[2]
        if not ok:break
    ok&=abs(l-best[0])<1e-6 and steps<=n;st=max(st,steps);b+=not ok
say('79.7 one division is best for all',c,b,'(%d unequal, at most %d steps)'%(nt,st))
# 79.8
def grow(n):
    """a random function on groups that grows with company"""
    W=np.triu(R.uniform(0,.6,size=(n,n))*(R.random((n,n))<.6),1);m=R.normal(0,.6,size=n);q=R.uniform(0,.15);u=R.uniform(0,.4)
    return lambda B:sum(m[i] for i in B)+sum(W[i,j] for i in B for j in B)+q*len(B)*(len(B)-1)+u*max(0,len(B)-n+1)
for kind in('grows with company','any'):
    c=b=y=0
    for _ in range(2500 if kind[0]=='g' else 1500):
        n=int(R.integers(2,6));g=R.normal(.5,1,size=n);h=R.uniform(0,1.2,size=n);d=R.uniform(0,.97)
        C=R.uniform(0,1.5,size=(n,n))*(R.random((n,n))<.7);np.fill_diagonal(C,0);ar,N=arcs(C);cap=[C[x] for x in ar]
        rho,v=grow(n),grow(n);noise={}
        def nz(B):return 0 if kind[0]=='g' or not B else noise.setdefault(tuple(B),R.normal(0,.5))
        K0={B:(1-d)*(h[list(B)].sum()-rho(B)-nz(B))+d*(g[list(B)].sum()-v(B)) if B else 0. for B in subs(range(n))}
        K={B:min(h[[i for i in B if i not in X]].sum()+K0[X] for X in subs(B)) for B in subs(range(n))}
        gs=[B for B in K0 if B];a=len(ar);lam=R.uniform(-.5,.6)
        if a==0:continue
        rows=[-N[list(B)].sum(0) for B in gs]+[-N[i] for i in range(n)]*2;rhs=[K0[B] for B in gs]+list(h)+list(g-lam)
        r=linprog(np.zeros(a),A_ub=np.array(rows),b_ub=rhs,bounds=[(0,x) for x in cap],method='highs')
        w=min(g[list(T)].sum()-lam*len(T)+K[tuple(i for i in A if i not in T)]+sum(C[j,i] for i in A for j in range(n) if j not in A) for A in subs(range(n)) if A for T in subs(A))
        if abs(w)<1e-7:continue
        c+=1;y+=r.status==0
        if kind[0]=='g':b+=(r.status==0)!=(w>0)
        else:b+=(r.status==0) and w<0
    say('79.8 alliances, temptation '+kind,c,b,'(%d possible)'%y)
print('done')
