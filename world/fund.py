"""Theorem 79.33 (what cannot be taken back) attacked with random linear programs,
and the published figures of the Korean rural cooperation fund put into it."""
import numpy as np, itertools, time
from scipy.optimize import linprog
rng=np.random.default_rng(79330); T0=time.time()
def formula(g,k,c):
    n=len(g); best=np.inf; ok=True
    for a in range(1,2**n):
        A=[i for i in range(n) if a>>i&1]; O=[i for i in range(n) if not a>>i&1]
        cin=c[np.ix_(O,A)].sum()
        if k[A].sum()+cin< -1e-9: ok=False
        for r in range(1,len(A)+1):
            for T in itertools.combinations(A,r):
                R=[i for i in A if i not in T]
                best=min(best,(g[list(T)].sum()+k[R].sum()+cin)/r)
    return best if ok else -np.inf
def lp(g,h,s,w,d,c,m):
    # cyclic payments with period m, flows y[s,j,i]; s=gamma/q-p (either sign); lam = least mean gain
    n=len(g); P=[(j,i) for j in range(n) for i in range(n) if j!=i]; E=len(P); N=m*E+1
    def t(i,u):
        v=np.zeros(N)
        for e,(j,l) in enumerate(P):
            if l==i: v[u*E+e]+=1
            if j==i: v[u*E+e]-=1
        return v
    A=[];b=[]
    tt=[[t(i,u) for u in range(m)] for i in range(n)]
    for i in range(n):
        for u in range(m):
            A.append(-tt[i][u]); b.append(h[i])
            v=tt[i][u].copy()
            # sum_{r>=1} d^r x(u+r), cyclic
            for r in range(1,m+1): v+=d**r/(1-d**m)*tt[i][(u+r)%m]
            A.append(-v); b.append(h[i]-s[i]+d/(1-d)*w[i])
        v=-sum(tt[i])/m; v[-1]=1; A.append(v); b.append(g[i])
    cc=np.zeros(N); cc[-1]=-1
    r=linprog(cc,A_ub=np.array(A),b_ub=b,bounds=[(0,c[p]) for _ in range(m) for p in P]+[(None,None)],method='highs')
    return -r.fun if r.status==0 else -np.inf
bad=n1=neg=0; mx=0
while n1<1500 and T0+300>time.time():
    n=int(rng.integers(2,5)); m=int(rng.integers(1,4)); d=rng.uniform(.05,.9)
    g=rng.uniform(-3,6,n); h=rng.uniform(0,5,n); s=rng.uniform(-3,4,n); f=rng.uniform(0,3,n)*(rng.random(n)<.6); w=g-f
    c=rng.uniform(0,3,(n,n))*(rng.random((n,n))<.7); np.fill_diagonal(c,0)
    k=np.minimum(h,(1-d)*(h-s)+d*w)
    F=formula(g,k,c); L=lp(g,h,s,w,d,c,m); n1+=1
    if F==-np.inf or L==-np.inf:
        neg+=1; bad+= F!=L
    else: mx=max(mx,abs(F-L)); bad+=abs(F-L)>1e-6
print(f"79.33(i): {n1} networks, formula against linear program with changing payments: violations {bad}, largest gap {mx:.1e}, impossible in both {neg}")
bad=0;mx=0
for _ in range(3000):
    m=int(rng.integers(1,7)); d=rng.uniform(0,.95); b=rng.uniform(0,3); w=rng.uniform(0,4)*(rng.random()<.6); p=rng.uniform(0,4)*(rng.random()<.6)
    A=[];B=[]
    for u in range(m):
        v=np.zeros(m)
        for r in range(m): v[(u+r)%m]+=d**r/(1-d**m) if d>0 else float(r==0)
        A.append(v); B.append(b/(1-d)+d*w/(1-d)+p)
    r=linprog(-np.ones(m)/m,A_ub=A,b_ub=B,bounds=[(0,None)]*m,method='highs')
    X=b+d*w+(1-d)*p; mx=max(mx,abs(-r.fun-X)); bad+=abs(-r.fun-X)>1e-6
print(f"79.33(ii): 3000 promises, greatest mean payment against b+dw+(1-d)p: violations {bad}, largest gap {mx:.1e}")
print("\nFIGURES, billion won. Sources: ministry data as reported to the National Assembly")
yr=lambda x,mo:12*x/mo
tot=339.4; print("rural fund, Jan 2017 to Oct 2026, 118 months: total",tot,"per year %.1f"%yr(tot,118),"share of promise %.1f%%"%(tot/10))
priv=[(92,94.66,'Aug 2024'),(103,115.325,'Jul 2025'),(115,153.28,'Jul 2026')]; pub=[149.51,159.589,171.47]
for i,(mo,x,l) in enumerate(priv):
    a=priv[i-1][:2] if i else (0,0); q=pub[i]-(pub[i-1] if i else 0)
    print(f"  firms up to {l}: {x:.1f}; since last date {yr(x-a[1],mo-a[0]):.1f} a year; public bodies {yr(q,mo-a[0]):.1f} a year")
print("  firms, all 115 months: %.1f a year; public bodies %.1f"%(yr(153.28,115),yr(171.47,115)))
sm=2350.5; print("supplier fund, firms, Jan 2011 to Aug 2024, 164 months: %.1f a year; rural fund, firms, to the same date: %.1f; ratio %.1f"%(yr(sm,164),yr(94.66,92),yr(sm,164)/yr(94.66,92)))
print("  if only the last 92 months had counted and the first 72 brought nothing: at most %.1f a year"%yr(sm,92))
china=18.1; three=43.5; prom=100.; paid=yr(tot,118)
for nm,L in (('treaty with China alone',china),('the three treaties of 2015',three)):
    print(f"{nm}: forecast loss of output {L}; with the promise {prom-L:+.1f}; with what was paid {paid-L:+.1f}; with firms alone {yr(153.28,115)-L:+.1f}")
print("promise as share of forecast rise of factory output (1390): %.1f%%; of tariffs saved at the end (6190.7): %.1f%%"%(100/1390*100,100/6190.7*100))
for d in (.5,.8,.9): print(f"  to hold the promise with b={yr(153.28,115):.1f}: withdrawable gain w >= {(100-yr(153.28,115))/d:.1f} a year at delta {d}, or pledge p >= {(100-yr(153.28,115))/(1-d):.1f}")
print("missing at end of October 2026: %.1f"%(1000-tot)); print("time %.0f s"%(time.time()-T0))
