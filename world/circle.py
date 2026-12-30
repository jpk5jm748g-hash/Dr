"""Attacks on Theorems 79.21 to 79.23: circles, shifting alliances, a lot without a keeper."""
import numpy as np, itertools
from scipy.optimize import linprog
from years import tree,weights,after
R=np.random.default_rng(7921)
def say(n,c,b,x=''):print('%-56s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
subs=lambda A:[T for m in range(len(A)+1) for T in itertools.combinations(A,m)]
# 79.21: circles {0,1} and {2,3}; related news inside; promise at the start, arrangements that ask and that no circle can cheat
c=b=y=m1=0
while c<700:
    n=4;C=[(0,1),(2,3)];pr=[R.dirichlet(np.ones(4)*.7) for _ in C];g=[R.normal(.3,1,size=(4,2)) for _ in C];h=R.uniform(0,1.2,size=n)   # gains of both members for each of four joint news
    ar=[(i,j) for i in C[0] for j in C[1]]+[(j,i) for i in C[0] for j in C[1]];cap=R.uniform(0,1.2,size=8)*(R.random(8)<.8);K=len(ar);N=np.zeros((n,K))
    for z,(i,j) in enumerate(ar):N[i,z]-=1;N[j,z]+=1
    # official payments f[a][b] for told news a,b of the circles; inside sharing makes only sums matter
    nv=16*K+1;L=np.zeros(nv);L[-1]=1;A=[];q=[]
    def S(k,told):
        r=np.zeros(nv)
        for o in range(4):
            a=(told,o) if k==0 else (o,told);u=4*a[0]+a[1];r[u*K:u*K+K]+=pr[1-k][o]*N[list(C[k])].sum(0)
        return r
    for k in(0,1):
        for tr in range(4):
            for li in range(4):
                if li!=tr:A.append(S(k,li)-S(k,tr));q.append(0)
            A.append(2*L-S(k,tr));q.append(g[k][tr].sum())
        for u in range(16):
            r=np.zeros(nv);r[u*K:u*K+K]=-N[list(C[k])].sum(0);A.append(r);q.append(h[list(C[k])].sum())
    z=linprog(-L,A_ub=np.array(A),b_ub=q,bounds=[(0,x) for _ in range(16) for x in cap]+[(-20,20)],method='highs')
    # not asking: two accounts
    G=[g[k].sum(1).min() for k in(0,1)];H=[h[list(C[k])].sum() for k in(0,1)];c01=cap[:4].sum();c10=cap[4:].sum()
    # net flow x from circle 0 to circle 1
    lo,hi=max(-c10,-H[1]),min(c01,H[0]);x=np.clip((G[0]-G[1])/2,lo,hi);want=min(G[0]-x,G[1]+x)/2
    c+=1;b+=z.status!=0 or abs(-z.fun-want)>1e-6;m1+=min(g[0].sum(1).min(),9)>g[0].min(0).sum()+1e-9
say('79.21 circles: asking against not asking',c,b,'(worst news not common in %d)'%m1)
# 79.22
def ext(f,a):
    o=np.argsort(-a);s=0;v=0
    for k,i in enumerate(o):
        s|=1<<int(i);nx=a[o[k+1]] if k+1<len(o) else 0.;v+=(a[i]-nx)*f[s]
    return v
def grow(n,size):
    W=np.triu(R.uniform(0,.8,size=(n,n))*(R.random((n,n))<.6),1);m=R.normal(-.3,.6,size=n);u=R.uniform(0,.6)
    return np.array([sum(m[i] for i in range(n) if B>>i&1)+sum(W[j,i] for i in range(n) for j in range(i) if B>>i&1 and B>>j&1)+u*max(0,bin(B).count('1')-n+1) for B in range(2**n)])*size
c=b=y=hole=0
for _ in range(2500):
    n=int(R.integers(2,5));m=int(R.integers(1,4));par,pr=tree(m);be=weights(par,pr,R.uniform(.5,1));g=R.normal(.1,.8,size=(m,n));k=R.uniform(0,1,size=(m,n));C=R.uniform(0,1,size=(m,n,n))*(R.random((m,n,n))<.5)
    for e in range(m):np.fill_diagonal(C[e],0)
    DD=[grow(n,1.) for _ in range(m)];Dn=after(par);full=2**n
    me=np.zeros((m,full))
    for e in range(m):
        for Sx in range(full):
            w=np.inf;free=(full-1)&~Sx;Y=free
            while True:
                A=[i for i in range(n) if (Sx|Y)>>i&1];w=min(w,sum(g[e,i] if Sx>>i&1 else k[e,i] for i in A)+sum(C[e,j,i] for i in A for j in range(n) if j not in A))
                if Y==0:break
                Y=(Y-1)&free
            me[e,Sx]=w
    ar=[(e,i,j) for e in range(m) for i in range(n) for j in range(n) if C[e,i,j]>0];M=len(ar);N=np.zeros((m,n,M))
    for z,(e,i,j) in enumerate(ar):N[e,i,z]-=1;N[e,j,z]+=1
    if M==0:continue
    A=[];q=[];tag=[]
    for e in range(m):
        for i in range(n):A.append(-N[e,i]);q.append(k[e,i]);tag.append(None)
        U=sum(be[f]*N[f] for f in range(m) if Dn[e,f]);Gg=sum(be[f]*g[f] for f in range(m) if Dn[e,f])
        for B in range(1,full):
            I=[i for i in range(n) if B>>i&1];A.append(-U[I].sum(0));q.append(Gg[I].sum()-be[e]*DD[e][B]);tag.append((e,B))
    A=np.array(A);q=np.array(q)
    # least violation; its prices are the weights
    r=linprog(np.r_[np.zeros(M),1],A_ub=np.c_[A,-np.ones(len(A))],b_ub=q,bounds=[(0,C[x]) for x in ar]+[(-1,None)],method='highs');bad=r.fun
    if abs(bad)<1e-7:continue
    c+=1;y+=bad<0
    def test(dv):
        v=np.zeros((m,n))
        for e in range(m):v[e]=dv[e]+(v[par[e]] if e else 0)
        return sum(be[e]*(ext(me[e],v[e])-ext(DD[e],dv[e])) for e in range(m))
    if bad<0:
        for _ in range(15):b+=test(R.exponential(size=(m,n))*(R.random((m,n))<.6))<-1e-7
    else:
        dv=np.zeros((m,n));w=-r.ineqlin.marginals
        for t,x in zip(tag,w):
            if t and x>0:
                for i in range(n):
                    if t[1]>>i&1:dv[t[0],i]+=x
        b+=test(dv)>-1e-9
        # do sets see it?
        def sets():
            w=np.inf
            for T in itertools.product(range(full),repeat=m):
                if any(e and T[par[e]]&~T[e] for e in range(m)):continue
                w=min(w,sum(be[e]*(me[e,T[e]]-DD[e][T[e]&~(T[par[e]] if e else 0)]) for e in range(m)))
            return w
        if n<4 or m<3:hole+=sets()>=-1e-9
say('79.22 shifting alliances: voices',c,b,'(%d possible; %d impossible ones that no set shows)'%(y,hole))
# the example of the book: persons 1 to 4 are 0 to 3, two years, person 3 gains 1 in the second and can pay 1 and 2
def example():
    n,m,full=4,2,16;g=np.zeros((2,4));g[1,3]=1;k=np.zeros((2,4));k[1,3]=1;C=np.zeros((2,4,4));C[1,3,1]=C[1,3,2]=1;D=np.zeros((2,16))
    for B in range(16):D[0,B]=(B&3)==3;D[1,B]=(B&5)==5
    assert all(D[e,A]+D[e,B]<=D[e,A|B]+D[e,A&B] for e in(0,1) for A in range(16) for B in range(16))
    me=np.array([[min(sum(g[e,i] if S>>i&1 else k[e,i] for i in range(4) if A>>i&1)+sum(C[e,j,i] for i in range(4) if A>>i&1 for j in range(4) if not A>>j&1) for A in range(16) if A&S==S) for S in range(16)] for e in(0,1)])
    w=min(me[0,a]-D[0,a]+me[1,b]-D[1,b&~a] for a in range(16) for b in range(16) if b&a==a)
    z=linprog(np.zeros(2),A_ub=[[1,1],[-1,0],[0,-1]],b_ub=[1,-1,-1],bounds=[(0,1)]*2,method='highs')
    v0,v1=np.array([1.,1,0,0]),np.array([2.,1,1,0]);t=ext(me[0],v0)+ext(me[1],v1)-ext(D[0],v0)-ext(D[1],v1-v0)
    print('the example of the book: least slack over all sets %g, voices %g, payments %s'%(w,t,'exist' if z.status==0 else 'do not exist'),flush=True)
example()
# 79.23
c=b=0
for M in range(2,6):
    P=list(itertools.permutations(range(M)))
    for _ in range(40):
        t,rh=P[R.integers(len(P))],P[R.integers(len(P))];cnt=np.bincount([t[s[rh[0]]] for s in P],minlength=M);c+=1;b+=cnt.min()!=cnt.max()
say('79.23 bundles',c,b)
print('done')
