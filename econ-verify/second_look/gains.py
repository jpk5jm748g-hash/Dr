# Chapter 64: gains without new resources
import numpy as np,math,itertools as it
from scipy.stats import norm,binom
from scipy.optimize import linprog,brentq
rng=np.random.default_rng(64)
# 1. idle capacity needed by the target path
g=np.cumprod([1.04,1.06,1.08,1.10,1.12]);pot=1.024**np.arange(1,6);imf=np.cumprod(1+np.array([2.83012,2.25508,2.13899,1.90392,1.8871059723])/100)
print('target level',g,'\nmin starting use, potential 2.4:',pot/g,'\n baseline of Part III:',imf/g)
# schedule: growth possible in each year with start use u0, potential 2.4%
def path(u0,G=(1.04,1.06,1.08,1.10,1.12),p=1.024):
    y=u0;c=1;ok=[]
    for x in G:c*=p;y=min(y*x,c);ok.append(y)
    return ok
for u0 in(.75,pot[-1]/g[-1],.80,.85,.9,1):
    y=np.r_[u0,path(u0)];print(round(u0,4),np.round(100*(y[1:]/y[:-1]-1),2))
# 2. square-root law: exact optimum for two gains, -> Phi(m/s)
def popt(n,C,lo,hi,pr):
    # best BIC/interim IR rule for a common project: maximise P(q) s.t. E[q(S-C)]>=0, S sum of virtual gains
    k=np.arange(n+1);w=binom.pmf(k,n,pr);vlo=lo-(hi-lo)*pr/(1-pr);S=k*hi+(n-k)*vlo-C
    o=np.argsort(-S);a=p=0
    for j in o:
        c=w[j]*S[j]
        if a+c>=0:a+=c;p+=w[j]
        else:
            p+=w[j]*a/-c;break
    return p
lo,hi,pr=0.,1.,.5;vlo=lo-(hi-lo)*pr/(1-pr);sg=math.sqrt(pr*hi**2+(1-pr)*vlo**2)
for kap in(.25,.5,1,2):
    m=brentq(lambda x:sg*norm.pdf(x)-kap*norm.cdf(x),-60 if kap>5 else -30,30);print('cost',kap,'sqrt n: limit',round(norm.cdf(m),5),[round(popt(n,kap*math.sqrt(n),lo,hi,pr),5) for n in(10,100,1000,10000,100000)])
print('fixed cost 5:',[round(popt(n,5,lo,hi,pr),4) for n in(10,20,50,100,1000,10000,100000)]);print('cost .1 n:',[f'{popt(n,.1*n,lo,hi,pr):.3g}' for n in(10,50,100,500,1000,2000)])
print('worst gain .02, cost 5:',[round(popt(n,5,.02,hi,pr),4) for n in(10,50,100,249,250,251,1000)])
# LP cross-check over all symmetric interim-feasible rules, small n (full type space, anonymous q(k), interim payments t0,t1)
def lp(n,C,lo,hi,pr):
    k=np.arange(n);w1=binom.pmf(k,n-1,pr);w=binom.pmf(np.arange(n+1),n,pr);N=n+3 # q0..qn, T(lo),T(hi) interim receipts
    QL=np.r_[w1,0];QH=np.r_[0,w1];A=[np.r_[-lo*QL,-1,0],np.r_[-hi*QH,0,-1],np.r_[hi*(QL-QH),1,-1],np.r_[lo*(QH-QL),-1,1],np.r_[C*w,n*(1-pr),n*pr]]
    s=linprog(np.r_[-w,0,0],A,np.zeros(5),bounds=[(0,1)]*(n+1)+[(None,None)]*2,method='highs');return -s.fun
e=max(abs(lp(n,C,l,1,p)-popt(n,C,l,1,p)) for n in(2,3,5,10,20,40) for C in(.3,1,2.5,6) for l in(0,.05,-.1) for p in(.3,.5,.7));print('LP difference',e)
# 3. free backstop in the fire-sale model
def model(n,A,pb,a,s,q0,qf,lam):
    def pq(q):
        D=np.zeros(n,bool)              # default set grows until it is consistent; the fixed point is unique
        while 1:
            p=pb.copy()
            if D.any():p[D]=np.linalg.solve(np.eye(D.sum())-A[np.ix_(D,D)],a[D]+q*s[D]+A[np.ix_(D,~D)]@pb[~D])
            E=D|(a+A@p+q*s<pb-1e-13)
            if (E==D).all():break
            D=E
        return p
    sale=lambda q:np.minimum(s,np.maximum(pb-a-A@pq(q),0)/q)
    return pq,sale,lambda q:max(qf,q0-lam*sale(q).sum())
pq,sale,F=model(2,np.array([[0,.4],[.4,0]]),np.array([.5,.5]),np.zeros(2),np.ones(2),1,.2,.4)
def eqs(F,l,h,c=None):
    H=(lambda q:max(c,F(q))) if c else F;g=np.linspace(l,h,801);v=np.array([H(x)-x for x in g]);r=[]
    for i,x in enumerate(g):
        if abs(v[i])<1e-9:r.append(x)
        elif i and v[i-1]*v[i]<0 and abs(v[i-1])>1e-9:r.append(brentq(lambda q:H(q)-q,g[i-1],x))
    return [x for i,x in enumerate(r) if i==0 or x-r[i-1]>1e-6]
print('equilibria',eqs(F,.2,1),'repaid',[pq(q)/.5 for q in(.2,.4,.6)])
for c in(.25,.39,.4,.41,.5,.6,.65):
    r=eqs(F,.2,1,c);bought=[max(0,sale(q).sum()-(1-q)/.4)*q for q in r];print('floor',c,'prices',np.round(r,4),'spent',np.round(bought,4),'capacity',round(c*max(0,2-(1-c)/.4),4))
n=ok=0
for _ in range(1500):
    A=rng.uniform(0,1,(3,3));np.fill_diagonal(A,0);A*=rng.uniform(.1,.8,3)/A.sum(0);par=(3,A,rng.uniform(.5,2,3),rng.uniform(0,.8,3),rng.uniform(.1,1.5,3),1.,.1,rng.uniform(.1,.6));pq,sale,F=model(*par);r=eqs(F,.1,1)
    if len(r)<2:continue
    n+=1;c=r[-2]+.5*(r[-1]-r[-2]);x=eqs(F,.1,1,c);y=eqs(F,.1,1,(r[-2]+max(r[-3] if len(r)>2 else .1,.1))/2);q=x[-1]
    z=len(x)==1 and abs(q-r[-1])<1e-5 and sale(q).sum()<=(1-q)/par[7]+1e-6 and len(y)>1;ok+=z
    if not z:print(r,c,x,y,F(c)-c)
print('random markets with several prices',n,'free backstop works',ok)
