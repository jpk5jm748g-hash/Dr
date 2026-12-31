"""Numbers behind the figures of Chapters 69 to 79 that are not taken from a table."""
import numpy as np, json
from math import comb,log,exp
rng=np.random.default_rng(2027); o={}
# 69.1 n warheads, m needed
def tail(n,m,q): return sum(comb(n,k)*q**k*(1-q)**(n-k) for k in range(m,n+1))
o['war']={str(q):[tail(n,5,q) if n>=5 else 0 for n in range(1,121)] for q in (.05,.1,.2,.4)}
# 70 assembly: exact error of a majority of n drawn by lot (n odd) against the bound
o['ass']={str(d):[[n,sum(comb(n,k)*(.5+d)**k*(.5-d)**(n-k) for k in range(0,(n+1)//2)),exp(-2*n*d*d)] for n in range(1,402,20)] for d in (.03,.05,.1)}
# 75 sample share, worst true share
def worst(m,e):
    b=0
    for th in np.linspace(.01,.99,99):
        k=np.arange(m+1); lp=np.array([log(comb(m,i))+i*log(th)+(m-i)*log(1-th) for i in k]); b=max(b,np.exp(lp)[abs(k/m-th)>e+1e-12].sum())
    return b
o['samp']={str(e):[[m,float(worst(m,e)),min(1,2*exp(-2*m*e*e))] for m in (10,20,40,60,80,100,150,200,300,400,600,800)] for e in (.05,.1)}
# 76 friends: growing network, and thresholds
n=4000; deg=np.zeros(n,int); ends=[0,1]; E=[(0,1)]
for v in range(2,n):
    t=set()
    while len(t)<min(2,v): t.add(ends[rng.integers(len(ends))])
    for u in t: E.append((u,v)); ends+=[u,v]
for a,b in E: deg[a]+=1; deg[b]+=1
nb=[[] for _ in range(n)]
for a,b in E: nb[a].append(b); nb[b].append(a)
fr=np.array([np.mean(deg[x]) for x in nb]); o['fr']=dict(mean=float(deg.mean()),end=float(deg.mean()+deg.var()/deg.mean()),frm=float(fr.mean()),less=float((deg<fr).mean()),h=np.bincount(np.minimum(deg,20)).tolist(),hf=np.histogram(np.minimum(fr,60),bins=np.arange(0,62,2))[0].tolist())
def crowd(t):
    k=0
    while True:
        j=int((t<=k).sum())
        if j==k: return k
        k=j
sg=np.arange(1,31); o['thr']=[[int(s),*[float(x) for x in np.percentile([crowd(np.round(rng.normal(25,s,100))) for _ in range(400)],(10,50,90))]] for s in sg]
# 78 crowd, waiting, languages
o['jury']={str(p):[[N,sum(comb(N,k)*p**k*(1-p)**(N-k) for k in range((N+1)//2,N+1))] for N in range(1,202,10)] for p in (.45,.51,.55,.6,.7)}
sim=[]
for p in (.55,.6,.7):
    for a in range(1,16):
        e=1/(1+(p/(1-p))**a); sim.append([p,a,e,a*(1-2*e)/(2*p-1)])
o['sp']=sim; chk=[]
for p,a in ((.55,4),(.6,5),(.7,3)):
    er=0;tm=0
    for _ in range(20000):
        x=0;t=0
        while abs(x)<a: x+=1 if rng.random()<p else -1; t+=1
        er+=x<0; tm+=t
    chk.append([p,a,er/2e4,tm/2e4])
o['spc']=chk; print('waiting, simulated',chk)
def lang(a,s,x):
    r=[x]
    for _ in range(4000): x+=.01*((1-x)*s*x**a-x*(1-s)*(1-x)**a); r.append(x)
    return r[::40]
o['lang']={'1.3':[lang(1.3,.45,x) for x in (.2,.4,.55,.62,.7,.9)],'0.7':[lang(.7,.45,x) for x in (.05,.2,.4,.6,.8,.95)]}
# 76.8 / 70.10 crises: probability that the account passes Z against the bound
def th(p,L,ep):
    lo,hi=1e-9,50.
    f=lambda x:p*exp(x*L*(1-p-ep))+(1-p)*exp(-x*L*(p+ep))-1
    for _ in range(200):
        c=(lo+hi)/2
        if f(c)<0: lo=c
        else: hi=c
    return lo
p,L=.1,1.; Zs=np.arange(0,9); o['deb']={}
for ep in (.03,.06):
    M=np.zeros(20000);S=np.zeros(20000)
    for _ in range(3000): S+=np.where(rng.random(20000)<p,L,0)-(p+ep)*L; M=np.maximum(M,S)
    t=th(p,L,ep); o['deb'][str(ep)]=[[int(z),float((M>z).mean()),exp(-t*z)] for z in Zs]
# 79 distrust: common gain against the weight of the future, Theorem on the price of distrust (ii)
g=np.array([6.,3.,1.]);h=np.array([2.,1.,.5]);r=np.array([5.,4.,3.])
def lam(d):
    ri=(1-d)*(g+r-h); base=np.maximum(g-h,ri)
    if np.maximum(0,base).sum()>g.sum(): return None
    lo,hi=0,g.sum()
    for _ in range(100):
        c=(lo+hi)/2
        if np.maximum(c,base).sum()<g.sum(): lo=c
        else: hi=c
    return lo
o['dis']=[[float(d),lam(d)] for d in np.linspace(0,.99,100)]
json.dump(o,open('results/figdata.json','w')); print({k:len(v) for k,v in o.items()}); print(o['fr']['mean'],o['fr']['end'],o['fr']['frm'],o['fr']['less'])
