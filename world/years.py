"""Attacks on Theorems 79.9 (time, chance and change) and 79.10 (insurance): the test against linear programs."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(799)
def say(n,c,b,x=''):print('%-52s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
def tree(m):
    par=[-1]+[int(R.integers(0,e)) for e in range(1,m)];pr=np.ones(m)
    for p in range(m):
        ch=[e for e in range(m) if par[e]==p]
        if ch:
            w=R.dirichlet(np.ones(len(ch)))
            for e,x in zip(ch,w):pr[e]=x
    return par,pr
def weights(par,pr,dl):
    b=np.ones(len(par))
    for e in range(1,len(par)):b[e]=b[par[e]]*pr[e]*dl
    return b
def after(par):
    m=len(par);D=np.zeros((m,m),bool)
    for e in range(m):
        x=e
        while x!=-1:D[x,e]=True;x=par[x]
    return D
def make(n,m):
    g=R.normal(.4,1.2,size=(m,n));h=R.uniform(0,1.5,size=(m,n));rho=np.where(R.random((m,n))<.6,np.maximum(0,R.normal(.4,1,size=(m,n))),-np.inf)
    C=R.uniform(0,1.6,size=(m,n,n))*(R.random((m,n,n))<.7)
    for e in range(m):np.fill_diagonal(C[e],0)
    a=R.random((m,n))<.3;b=np.where(R.random((m,n))<.3,R.uniform(.5,2,size=(m,n)),0.);b[0]=np.where(R.random(n)<.7,1.,b[0]);return g,h,rho,C,a,b
def demands(X,l):
    g,h,rho,C,a,b=X;k=np.where(a,np.minimum(h,g-l),h);d=np.maximum(g+rho-h,np.where(b>0,l*b,-np.inf));return k,d
def lp(X,par,be):
    g,h,rho,C,a,b=X;m,n=g.shape;D=after(par);ar=[(e,i,j) for e in range(m) for i in range(n) for j in range(n) if C[e,i,j]>0];A=[];q=[];M=len(ar)
    N=np.zeros((m,n,M+1))
    for z,(e,i,j) in enumerate(ar):N[e,i,z]-=1;N[e,j,z]+=1
    L=np.zeros(M+1);L[-1]=1
    for e in range(m):
        for i in range(n):
            A.append(-N[e,i]);q.append(h[e,i])
            if a[e,i]:A.append(L-N[e,i]);q.append(g[e,i])
            U=sum(be[f]*N[f,i] for f in range(m) if D[e,f])/be[e];G=sum(be[f]*g[f,i] for f in range(m) if D[e,f])/be[e]
            if rho[e,i]>-np.inf:A.append(-U);q.append(G-(g+rho-h)[e,i])
            if b[e,i]>0:A.append(b[e,i]*L-U);q.append(G)
    r=linprog(-L,A_ub=np.array(A),b_ub=q,bounds=[(0,C[x]) for x in ar]+[(0,50)],method='highs');return -r.fun if r.status==0 else None
def slack(X,par,be,l):
    """least value of right side minus left side of the test (79.12), over all T"""
    g,h,rho,C,a,b=X;m,n=g.shape;k,d=demands(X,l);full=2**n;me=np.full((m,full),np.inf)
    for e in range(m):
        for A in range(full):
            In=[i for i in range(n) if A>>i&1];ci=C[e][np.ix_([j for j in range(n) if j not in In],In)].sum();S=A
            while True:
                v=ci+sum(g[e,i] if S>>i&1 else k[e,i] for i in In);me[e,S]=min(me[e,S],v)
                if S==0:break
                S=(S-1)&A
    ch=[[f for f in range(m) if par[f]==e] for e in range(m)]
    # least over T by going back through the tree: state = who is already in T
    best=np.zeros((m,full))
    for e in range(m-1,-1,-1):
        val=be[e]*me[e]+sum((best[f] for f in ch[e]),np.zeros(full))
        for old in range(full):
            w=np.inf;free=(full-1)&~old;S=free
            while True:
                t=val[old|S]-be[e]*sum(d[e,i] for i in range(n) if S>>i&1);w=min(w,t)
                if S==0:break
                S=(S-1)&free
            best[e,old]=w
    return best[0,0]
def sums(X,par,be,l):
    """greatest total worth at the start among payments that meet the demands for l; the worths U"""
    g,h,rho,C,a,b=X;m,n=g.shape;k,d=demands(X,l);D=after(par);ar=[(e,i,j) for e in range(m) for i in range(n) for j in range(n) if C[e,i,j]>0];M=len(ar);N=np.zeros((m,n,M))
    for z,(e,i,j) in enumerate(ar):N[e,i,z]-=1;N[e,j,z]+=1
    A=[];q=[]
    for e in range(m):
        for i in range(n):
            A.append(-N[e,i]);q.append(k[e,i]+1e-8)
            if d[e,i]>-np.inf:A.append(-sum(be[f]*N[f,i] for f in range(m) if D[e,f])/be[e]);q.append(sum(be[f]*g[f,i] for f in range(m) if D[e,f])/be[e]-d[e,i]+1e-8)
    r=linprog(np.zeros(M),A_ub=np.array(A),b_ub=q,bounds=[(0,C[x]) for x in ar],method='highs')
    if r.status:return None
    t=N@r.x;U=np.array([[sum(be[f]*(g+t)[f,i] for f in range(m) if D[e,f])/be[e] for i in range(n)] for e in range(m)]);return U

if __name__=='__main__':
    c=b=y=0
    for _ in range(3500):
        n=int(R.integers(2,4));m=int(R.integers(1,8));par,pr=tree(m);be=weights(par,pr,R.uniform(.4,1));X=make(n,m);l=lp(X,par,be);c+=1
        if l is None:b+=slack(X,par,be,0.)>1e-7
        else:
            y+=1;b+=slack(X,par,be,l)<-1e-6
            if l<49:b+=slack(X,par,be,l+1e-4)>-1e-9
    say('79.9(i),(ii) the test',c,b,'(%d possible)'%y)
    # plans that change: best course; nobody wants to renegotiate
    c=b=ch=0
    while c<250:
        n=2;par,pr=[-1,0,0],np.array([1,.5,.5]);be=weights(par,pr,R.uniform(.5,1));P=[make(n,3) for _ in range(2)]
        if min(x[3].sum() for x in P)<=0:continue
        a0,b0=P[0][4],P[0][5]
        def course(z):return tuple(np.array([P[z[e]][q][e] for e in range(3)]) for q in range(4))+(a0,b0)
        L={z:lp(course(z),par,be) for z in itertools.product(range(2),repeat=3)};ok=[z for z in L if L[z] is not None]
        if not ok:continue
        top=max(L[z] for z in ok);Q=[z for z in ok if L[z]>top-1e-9];tot={}
        for z in Q:
            U=sums(course(z),par,be,top)
            if U is not None:tot[z]=(U[0].sum(),U)
        if not tot:continue
        z=max(tot,key=lambda x:tot[x][0]);U=tot[z][1];c+=1;ch+=len(set(z))>1
        for e in (1,2):
            for p in range(2):
                y2=list(z);y2[e]=p;X=course(y2);k,d=demands(X,top)
                # is there a continuation in e, worth no less to each and more in sum?
                g=X[0][e];S=g.sum()
                if S<=U[e].sum()+1e-5:continue
                C=X[3][e];ar=[(0,1),(1,0)];N=np.array([[-1,1],[1,-1.]]);r=linprog([0,0],A_ub=np.r_[-N,-N],b_ub=np.r_[k[e],g-np.maximum(U[e]+1e-6,np.where(d[e]>-np.inf,d[e],-1e9))],bounds=[(0,C[0,1]),(0,C[1,0])],method='highs')
                b+=r.status==0
    say('79.9(iii) best course, nobody renegotiates',c,b,'(%d change the plan)'%ch)
    c=b=w=0
    for _ in range(1500):
        n=int(R.integers(2,4));m=int(R.integers(2,7));par,pr=tree(m);be=weights(par,pr,R.uniform(.4,1));g,h,rho,C,a,bb=make(n,m);rho=np.full_like(g,-np.inf)
        g=g+.6
        def m0(e,S):
            o=[i for i in range(n) if i not in S];return min(g[e,list(S)].sum()+h[e,list(Y)].sum()+C[e][np.ix_([j for j in range(n) if j not in S and j not in Y],list(S)+list(Y))].sum() for q in range(len(o)+1) for Y in itertools.combinations(o,q))
        Ss=[S for q in range(1,n+1) for S in itertools.combinations(range(n),q)]
        one=min(m0(e,S)/len(S) for e in range(m) for S in Ss);two=min(sum(be[e]*m0(e,S) for e in range(m))/be.sum()/len(S) for S in Ss)
        if one<0:continue
        A1=np.ones((m,n),bool);Z=np.zeros((m,n));B1=Z.copy();B1[0]=be.sum()
        l1=lp((g,h,rho,C,A1,Z),par,be);l2=lp((g,h,rho,C,~A1,B1),par,be);c+=1;w+=two>one+1e-6
        b+=l1 is None or l2 is None or abs(l1-one)>1e-6 or abs(l2-two)>1e-6 or two<one-1e-9
    say('79.10(i) the worth of insurance',c,b,'(%d with a gain)'%w)
    # the fund
    c=b=y=0
    for _ in range(1500):
        n=int(R.integers(2,5));m=int(R.integers(2,6));par,pr=tree(m);be=weights(par,pr,R.uniform(.4,1));k=R.normal(.2,.8,size=(m,n));C=R.uniform(0,1.3,size=(m,n+1,n+1))*(R.random((m,n+1,n+1))<.7)
        for e in range(m):np.fill_diagonal(C[e],0)
        ar=[(e,i,j) for e in range(m) for i in range(n+1) for j in range(n+1) if C[e,i,j]>0];A=np.zeros((m*n,len(ar)));cost=np.zeros(len(ar))
        for z,(e,i,j) in enumerate(ar):
            if i<n:A[e*n+i,z]+=1
            else:cost[z]+=be[e]
            if j<n:A[e*n+j,z]-=1
            else:cost[z]-=be[e]
        r=linprog(cost,A_ub=A,b_ub=k.ravel(),bounds=[(0,C[x]) for x in ar],method='highs')
        want=0;can=True
        for e in range(m):
            w=-1e9
            for q in range(n+1):
                for S in itertools.combinations(range(n),q):
                    S=list(S);o=[j for j in range(n) if j not in S];w=max(w,-k[e,S].sum()-C[e][np.ix_(o,S+[n])].sum());can&=k[e,S].sum()+C[e][np.ix_(o+[n],S)].sum()>=-1e-12
            want+=be[e]*w
        c+=1;y+=can;b+=(r.status==0)!=can or can and abs(r.fun-want)>1e-6
    say('79.10(iii) the least fund',c,b,'(%d possible)'%y)
    # the two villages: long tree of coins, the end is closed by the fixed payments of the text
    b=c=0
    for dl in np.linspace(.4,.95,56):
        F=lambda x:dl*(2+x/2)/(1-dl/2);x=np.linspace(-3,1,40001);ok=2+x<=2*dl/(1-dl)-F(x)+1e-12;top=x[ok].max() if ok.any() else None
        want=min(1,dl/(1-dl)-2);c+=1
        if want>=-3:b+=top is None or abs(top-want)>2e-4
    say('two villages',c,b)
    print('done')
