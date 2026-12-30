"""Attacks on Theorems 79.12 to 79.14: steady years, hidden news, money that is kept."""
import numpy as np, itertools
from scipy.optimize import linprog
from years import tree,weights,after,make,demands
R=np.random.default_rng(7912)
def say(n,c,b,x=''):print('%-52s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
# 79.12(i): people with their own patience and concave worth, payments and savings of period P
def pwl():
    s=np.sort(R.uniform(0,2,size=3))[::-1];s[-1]=max(s[-1],.05);x=np.r_[0,np.cumsum(R.uniform(.3,1,size=2))]-.6;a=[0.]
    for q in range(1,3):a.append(a[-1]+(s[q-1]-s[q])*x[q])
    return s,np.array(a)            # phi(y)=min_q s_q y + a_q
c=b=y=0
while c<2500:
    n=int(R.integers(2,5));P=int(R.integers(2,5));g=R.normal(.2,.9,size=n);l=R.uniform(-1.5,0,size=n);dl=R.uniform(.1,.95,size=n);ph=[pwl() for _ in range(n)]
    lev=R.normal(0,.5,size=n);d=np.array([min(s*lev[i]+a) for i,(s,a) in enumerate(ph)])/(1-dl);Rr=R.uniform(.3,1);sb=R.uniform(0,1.5)
    C=R.uniform(0,1.2,size=(n,n))*(R.random((n,n))<.7);np.fill_diagonal(C,0);ar=[(i,j) for i in range(n) for j in range(n) if C[i,j]>0];M=len(ar)
    a=np.maximum(l,lev);w=min(g[list(A)].sum()+sum(C[j,i] for i in A for j in range(n) if j not in A)-a[list(A)].sum() for q in range(1,n+1) for A in itertools.combinations(range(n),q))
    if abs(w)<1e-6:continue
    nv=P*M+P*n+P*n                   # flows, savings, worths
    Y=np.zeros((P,n,nv))
    for p in range(P):
        for z,(i,j) in enumerate(ar):Y[p,i,p*M+z]-=1;Y[p,j,p*M+z]+=1
        for i in range(n):Y[p,i,P*M+p*n+i]-=1;Y[p,i,P*M+((p-1)%P)*n+i]+=Rr
    A=[];q=[]
    for p in range(P):
        for i in range(n):
            A.append(-Y[p,i]);q.append(g[i]-l[i]);s,k=ph[i]
            for m in range(3):r=-s[m]*Y[p,i];r[P*M+P*n+p*n+i]+=1;A.append(r);q.append(k[m]+s[m]*g[i])
            r=np.zeros(nv)
            for u in range(P):r[P*M+P*n+((p+u)%P)*n+i]-=dl[i]**u/(1-dl[i]**P)
            A.append(r);q.append(-d[i])
    r=linprog(np.zeros(nv),A_ub=np.array(A),b_ub=q,bounds=[(0,C[x]) for x in ar]*P+[(0,sb)]*(P*n)+[(None,None)]*(P*n),method='highs')
    c+=1;y+=r.status==0;b+=(r.status==0)!=(w>0)
say('79.12(i) steady years, any taste and patience',c,b,'(%d possible)'%y)
# 79.13: two persons, start and two public events; in each event each learns one of two things; all arrangements that ask
c=b=y=0;gain=0
while c<400:
    pr=R.uniform(.2,.8);dl=R.uniform(.5,1);be=[1,pr*dl,(1-pr)*dl];h=R.uniform(0,1.2,size=(3,2));rho=np.where(R.random((3,2))<.5,R.uniform(0,2,size=(3,2)),-np.inf)
    lo=R.normal(.2,.8,size=(3,2));up=R.uniform(0,1.5,size=(3,2));pu=R.uniform(.2,.8,size=(3,2));hint=R.uniform(0,.5,size=2)  # good news at the start also raises later gains
    C=R.uniform(0,1.5,size=(3,2));bb=np.where(R.random((3,2))<.5,1.,0.);bb[0]=1.
    # histories of news: start (a0,a1), later (a0,a1,x0,x1)
    H0=list(itertools.product((0,1),repeat=2));H1=list(itertools.product((0,1),repeat=4))
    idx={};k=0
    for H in H0:
        for q in(0,1):idx[0,H,q]=k;k+=1
    for e in(1,2):
        for H in H1:
            for q in(0,1):idx[e,H,q]=k;k+=1
    nv=k+1
    def t(e,H,i):
        r=np.zeros(nv);r[idx[e,H,0]]=(-1 if i==0 else 1);r[idx[e,H,1]]=(1 if i==0 else -1);return r   # flow 0: from 0 to 1
    p=lambda e,i,x:pu[e,i] if x else 1-pu[e,i]
    def late(e,i,a,x):  # expected receipt of i in e after telling a at the start and x now
        o=1-i;r=np.zeros(nv)
        for ao in(0,1):
            for xo in(0,1):
                H=(a,ao,x,xo) if i==0 else (ao,a,xo,x);r+=p(0,o,ao)*p(e,o,xo)*t(e,H,i)
        return r
    def now(i,a):
        o=1-i;r=np.zeros(nv)
        for ao in(0,1):r+=p(0,o,ao)*t(0,(a,ao) if i==0 else (ao,a),i)
        return r
    def own(e,i,a):return lo[e,i]+hint[i]*a+pu[e,i]*up[e,i]
    A=[];q=[];L=np.zeros(nv);L[-1]=1
    for i in(0,1):
        for a in(0,1):
            for e in(1,2):
                for x in(0,1):
                    A.append(late(e,i,a,1-x)-late(e,i,a,x));q.append(0)
                    if bb[e,i]:A.append(L-late(e,i,a,x));q.append(lo[e,i]+hint[i]*a+up[e,i]*x)
                    if rho[e,i]>-np.inf:A.append(-late(e,i,a,x));q.append(h[e,i]-rho[e,i])
            S=lambda r0:now(i,r0)+sum(be[e]*sum(p(e,i,x)*late(e,i,r0,x) for x in(0,1)) for e in(1,2))
            A.append(S(1-a)-S(a));q.append(0)
            fut=sum(be[e]*own(e,i,a) for e in(1,2))
            A.append(L-S(a));q.append(lo[0,i]+up[0,i]*a+fut)
            if rho[0,i]>-np.inf:A.append(-S(a));q.append(h[0,i]-rho[0,i]+fut)
    for e,Hs in((0,H0),(1,H1),(2,H1)):
        for H in Hs:
            for i in(0,1):A.append(-t(e,H,i));q.append(h[e,i])
    r=linprog(-L,A_ub=np.array(A),b_ub=q,bounds=[(0,C[e,f]) for (e,H,f) in idx]+[(0,20)],method='highs')
    # without asking
    def D(l):
        G=np.array([[lo[0,i]+sum(be[e]*own(e,i,0) for e in(1,2)) for i in(0,1)]]+[[lo[e,i] for i in(0,1)] for e in(1,2)]);N=np.array([[sum(be[e]*own(e,i,0) for e in(1,2)) for i in(0,1)],[0,0],[0,0]])
        return np.maximum(np.where(bb>0,l-G,-np.inf),rho-h-N)
    def ok(l):
        d=D(l);m=np.zeros((3,4))
        for e in range(3):
            cin=[0,C[e,1],C[e,0],0]
            for S in range(4):m[e,S]=min(cin[X]+sum(h[e,i] for i in(0,1) if X>>i&1 and not S>>i&1) for X in range(4) if X&S==S)
        w=1e9
        for T in itertools.product(range(4),repeat=3):
            if T[0]&~T[1] or T[0]&~T[2]:continue
            v=sum(be[e]*m[e,T[e]] for e in range(3));z=sum(be[e]*d[e,i] for e in range(3) for i in(0,1) if T[e]>>i&1 and (e==0 or not T[0]>>i&1));w=min(w,1e9 if z==-np.inf else v-z)
        return w>=-1e-9
    # the hidden hint is known at the start only; so the worst case later must be possible for every past
    if hint.max()>0 and R.random()<.5:hint[:]=0;continue
    c+=1
    if r.status:b+=ok(0.);continue
    y+=1;l=-r.fun
    if hint.max()==0:b+=not ok(l-1e-6) or (l<19.9 and ok(l+1e-5))
    else:b+=ok(l+1e-5) and l<19.9        # fixed payments never do better than asking; equality needs news that renew
say('79.13 asking against not asking',c,b,'(%d possible)'%y)
# 79.14
c=b=y=0
while c<1200:
    n=2;m=int(R.integers(2,5));par,pr=tree(m);be=weights(par,pr,R.uniform(.4,1));X=make(n,m);l=R.uniform(0,.8);g,h,rho,C,a,bb=X;k,d=demands(X,l);big=R.random()<.4;sig=np.full((m,n),40.) if big else R.uniform(0,1.5,size=(m,n));D=after(par)
    ar=[(e,i,j) for e in range(m) for i in range(n) for j in range(n) if C[e,i,j]>0];M=len(ar);nv=M+m*n;N=np.zeros((m,n,nv))
    for z,(e,i,j) in enumerate(ar):N[e,i,z]-=1;N[e,j,z]+=1
    for e in range(1,m):
        for i in range(n):N[e,i,M+e*n+i]+=1;N[par[e],i,M+e*n+i]-=be[e]/be[par[e]]
    A=[];q=[]
    for e in range(m):
        for i in range(n):
            A.append(-N[e,i]);q.append(k[e,i])
            if d[e,i]>-np.inf:A.append(-sum(be[f]*N[f,i] for f in range(m) if D[e,f])/be[e]);q.append(sum(be[f]*g[f,i] for f in range(m) if D[e,f])/be[e]-d[e,i])
    r=linprog(np.zeros(nv),A_ub=np.array(A),b_ub=q,bounds=[(0,C[x]) for x in ar]+[(0,sig[e,i] if e else 0) for e in range(m) for i in range(n)],method='highs')
    # for each person the sets A_i, T_i over events; states 0 none,1 in A,2 in T
    per=[]
    for i in range(n):
        o=[]
        for st in itertools.product(range(3),repeat=m):
            if any(e and st[par[e]]==2 and st[e]!=2 for e in range(m)):continue
            v=sum(be[e]*(g[e,i] if st[e]==2 else k[e,i]) for e in range(m) if st[e])
            ent=[d[e,i] for e in range(m) if st[e]==2 and (e==0 or st[par[e]]!=2)]
            if -np.inf in ent:continue
            v-=sum(be[e]*d[e,i] for e in range(m) if st[e]==2 and (e==0 or st[par[e]]!=2))
            late=[e for e in range(1,m) if st[e] and not st[par[e]]]
            if big and late:continue
            v+=sum(be[e]*sig[e,i] for e in late);o.append((v,np.array([x>0 for x in st])))
        per.append(o)
    V0=np.array([x[0] for x in per[0]]);V1=np.array([x[0] for x in per[1]]);A0=np.array([x[1] for x in per[0]]);A1=np.array([x[1] for x in per[1]]);bc=np.array(be)
    W=V0[:,None]+V1[None]+(A0&True)@0 if False else V0[:,None]+V1[None]+(A0*(bc*C[:,1,0]))@(~A1).T.astype(float)+((~A0)*(bc*C[:,0,1]))@A1.T.astype(float)
    w=np.sort(W.ravel());w=w[0] if abs(w[0])>1e-9 else 0.
    if -1e-6<w<0:continue
    c+=1;y+=r.status==0;b+=(r.status==0)!=(w>=0)
say('79.14 money that is kept',c,b,'(%d possible)'%y)
print('done')
