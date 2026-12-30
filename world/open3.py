"""Attacks on Theorems 79.18 to 79.20: softened threats, lots without trust, plots."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(7918)
def say(n,c,b,x=''):print('%-56s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
# 79.18(i): is there any scheme, with payments of period P in the plan and other ones after a return, that keeps her with less?
c=b=0;gap=[]
for _ in range(1500):
    g,h,rho=R.normal(.3,1),R.uniform(0,1.5),R.uniform(0,3);dl=R.uniform(.1,.95);mu=R.random();P=int(R.integers(1,4));B=int(R.integers(1,4))
    if g+rho-h<=.05:continue
    # states: in, never broken, phase 0..P-1 ; in after a return, phase 0..B-1 (then again phase 0..). payments t, worths V ; X worth of being out
    n=P+B;nv=2*n+1;Ae=[];be=[];A=[];q=[];x=2*n
    nxt=[(p+1)%P for p in range(P)]+[P+(p+1)%B for p in range(B)]
    for s in range(n):
        r=np.zeros(nv);r[n+s]+=1;r[s]-=1;r[n+nxt[s]]-=dl;Ae.append(r);be.append(g)          # V=g+t+dV'
        r=np.zeros(nv);r[s]-=1;r[n+nxt[s]]-=dl;r[x]+=dl;A.append(r);q.append(h-rho)               # stay
    r=np.zeros(nv);r[x]=1-(1-mu)*dl;r[n+P]-=mu;Ae.append(r);be.append(0)                             # X
    cost=np.zeros(nv);cost[:P]=1/P
    z=linprog(cost,A_ub=np.array(A),b_ub=q,A_eq=np.array(Ae),b_eq=be,bounds=[(-h,20)]*n+[(None,None)]*(n+1),method='highs')
    d=dl*(1-mu);want=max(-h,-((1-d)*(h-rho)+d*g));c+=1;b+=z.status!=0 or abs(z.fun-want)>1e-6
say('79.18(i) least payment that keeps her',c,b)
# 79.19
c=b=0
for _ in range(3000):
    M=int(R.integers(2,30));n=int(R.integers(2,6));o=R.integers(0,M,size=n-1).sum();c+=1;b+=len({(u+o)%M for u in range(M)})!=M
    k=int(R.integers(2,7));p=R.dirichlet(np.ones(k));f=np.floor(p*M);miss=int(round(M-f.sum()));f[:miss]+=1;c+=1;b+=f.sum()!=M or np.abs(f/M-p).max()>1/M+1e-12
    dl=R.uniform(.5,.9999);seq=R.permutation(np.repeat(np.arange(k),f.astype(int)));v=R.uniform(-1,1,size=k);w=dl**np.arange(M)*(1-dl)/(1-dl**M);C=np.abs(v).max();m=v[seq].mean()
    c+=1;b+=max(abs((w*np.roll(v[seq],-s)).sum()-m) for s in range(M))>C*M*(1-dl)+1e-9
say('79.19 lots and turns',c,b)
# 79.20(i): three persons with two news each; arrangements that no group can cheat, against payments that ask nothing
c=b=y=same=0
while c<1200:
    n=3;Rp=list(itertools.product((0,1),repeat=n));pr=R.uniform(.2,.8,size=n);low=R.normal(.2,.8,size=n);up=R.uniform(.1,1.5,size=n);h=R.uniform(0,1.3,size=n)
    ar=[(i,j) for i in range(n) for j in range(n) if i!=j];cap=R.uniform(0,1.3,size=6)*(R.random(6)<.8);D={}
    Bs=[B for k in range(1,n+1) for B in itertools.combinations(range(n),k)]
    for B in Bs:D[B]=(R.uniform(0,.8)*len(B)**R.uniform(.8,1.4)-h[list(B)].sum()+R.normal(0,.3)) if R.random()<.6 and len(B)<n else -np.inf
    nv=6*8+1;N=np.zeros((n,6))
    for z,(i,j) in enumerate(ar):N[i,z]-=1;N[j,z]+=1
    def S(B,rep):
        o=[i for i in range(n) if i not in B];r=np.zeros(nv)
        for ot in itertools.product((0,1),repeat=len(o)):
            a=[0]*n
            for i,x in zip(B,rep):a[i]=x
            w=1.
            for i,x in zip(o,ot):a[i]=x;w*=pr[i] if x else 1-pr[i]
            k=Rp.index(tuple(a));r[6*k:6*k+6]+=w*N[list(B)].sum(0)
        return r
    A=[];q=[];L=np.zeros(nv);L[-1]=1
    for B in Bs:
        for tr in itertools.product((0,1),repeat=len(B)):
            for li in itertools.product((0,1),repeat=len(B)):
                if li!=tr:A.append(S(B,li)-S(B,tr));q.append(0)
            if D[B]>-np.inf:A.append(-S(B,tr));q.append(-D[B])
    for i in range(n):
        for x in(0,1):A.append(L-S((i,),(x,)));q.append(low[i]+up[i]*x)
        for k in range(8):r=np.zeros(nv);r[6*k:6*k+6]=-N[i];A.append(r);q.append(h[i])
    z=linprog(-L,A_ub=np.array(A),b_ub=q,bounds=[(0,cap[e]) for _ in range(8) for e in range(6)]+[(-20,20)],method='highs')
    A2=[];q2=[]
    for i in range(n):A2+= [np.r_[-N[i],1],np.r_[-N[i],0]];q2+=[low[i],h[i]]
    for B in Bs:
        if D[B]>-np.inf:A2.append(np.r_[-N[list(B)].sum(0),0]);q2.append(-D[B])
    z2=linprog(np.r_[np.zeros(6),-1],A_ub=np.array(A2),b_ub=q2,bounds=[(0,x) for x in cap]+[(-20,20)],method='highs')
    c+=1
    if z.status or z2.status:b+=(z.status==0)!=(z2.status==0)
    else:y+=1;b+=abs(z.fun-z2.fun)>1e-6
say('79.20(i) asking against not asking, with plots',c,b,'(%d possible)'%y)
print('done')
