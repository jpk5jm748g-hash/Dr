"""Red team on Theorems 79.35 to 79.46 with methods that the first programs did not use: linear programs over all contracts,
worths that are not quadratic, exact fractions, and attempts to break each condition."""
import numpy as np, time
from fractions import Fraction as Fr
from scipy.optimize import linprog, minimize_scalar, brentq
rng=np.random.default_rng(20261231); T0=time.time()
# A. 79.39(i),(ii): worth functions with v'(x+z) >= m - z/(beta x) near x but otherwise arbitrary concave (power, log, exponential)
bad=[0]*4; n=0; tight=9
def fam(m,x):
    k=rng.integers(3)
    if k==0: e=rng.uniform(.1,.9); return lambda p: x*(m/p)**e, lambda y: m*x**(1/e)*(y**(1-1/e))/(1-1/e)      # demand x(m/p)^e
    if k==1: a=rng.uniform(.05,.6)*x; return lambda p: np.maximum(x+a*np.log(m/p),0), lambda y: -a*m*np.exp(-(y-x)/a)
    a=rng.uniform(.2,1.)*x/m; return lambda p: np.maximum(x-a*(p-m),0), lambda y: m*(y-x)-(y-x)**2/(2*a)
for _ in range(3000):
    I=int(rng.integers(2,7));K=int(rng.integers(2,6)); x=rng.uniform(.3,3,(I,K)); m=rng.uniform(1,4,I); lo,hi=m.min(),m.max(); c=rng.uniform(lo,hi,K)
    H=[[fam(m[i],x[i,k]) for k in range(K)] for i in range(I)]
    # least response rate on the range of prices: beta = min (change of use)/(x * change of price)
    pg=np.linspace(lo,hi,60); be=1e9
    for i in range(I):
        for k in range(K):
            d=pg-m[i]; o=abs(d)>1e-9; be=min(be,(-(H[i][k][0](pg)-x[i,k])[o]/(x[i,k]*d[o])).min())
    if be<=1e-9: continue
    X=x.sum(); w=x/X; mb=(w*m[:,None]).sum(); vm=(w*(m[:,None]-mb)**2).sum(); cb=(w.sum(0)@c); vc=(w.sum(0)@(c-cb)**2)
    G=0
    for i in range(I):
        for k in range(K): D_,V=H[i][k]; y=D_(c[k]); G+=V(y)-V(x[i,k])-c[k]*(y-x[i,k])
    L=.5*be*X*((mb-cb)**2+(vm**.5-vc**.5)**2); bad[0]+=G<L-1e-8; tight=min(tight,G/max(L,1e-12)); n+=1
    G2=0; pi=(w*m[:,None]).sum(0)/w.sum(0)
    for k in range(K):
        q=brentq(lambda p: sum(H[i][k][0](p) for i in range(I))-x[:,k].sum(),lo,hi) if lo<hi else lo
        for i in range(I): D_,V=H[i][k]; y=D_(q); g=V(y)-V(x[i,k])-q*(y-x[i,k]); bad[1]+=g<-1e-8; G2+=g
    bad[2]+=G2<.5*be*X*(vm-(w.sum(0)@(pi-mb)**2))-1e-8
print(f"A. worths that are not quadratic, {n} economies: price list {bad[0]}, someone loses {bad[1]}, kept totals {bad[2]} violations; least ratio of gain to bound {tight:.3f}")
# B. 79.40 in exact fractions, with classes
b=0
for _ in range(2000):
    K=int(rng.integers(2,8)); w=[Fr(int(a)) for a in rng.integers(1,9,K)]; S=sum(w); w=[a/S for a in w]; c=[Fr(int(a),7) for a in rng.integers(1,40,K)]; h=[Fr(int(a),7) for a in rng.integers(1,40,K)]; m=[Fr(int(a),7) for a in rng.integers(1,40,K)]; cl=[int(a) for a in rng.integers(0,3,K)]; E=lambda f: sum(a*f(k) for k,a in enumerate(w))
    gain=lambda p: E(lambda k:(m[k]-c[k])*(m[k]-p[k])-(m[k]-p[k])**2/2)
    b+=gain(c)-gain(h)!=E(lambda k:(h[k]-c[k])**2)/2
    mu=[sum(w[j]*c[j] for j in range(K) if cl[j]==cl[k])/sum(w[j] for j in range(K) if cl[j]==cl[k]) for k in range(K)]; cb=E(lambda k:c[k]); q=[cb]*K; hc=[h[next(j for j in range(K) if cl[j]==cl[k])] for k in range(K)]
    b+=gain(hc)>gain(mu); b+=gain(mu)-gain(q)!=E(lambda k:(mu[k]-cb)**2)/2; b+=gain(c)-gain(q)!=E(lambda k:(c[k]-cb)**2)/2
print(f"B. exact fractions, 2000 cases, best price for each class included: {b} violations")
# C. 79.45: over ALL contracts (any payment for each use on a grid of types) the fixed parts of efficient contracts collapse to one number
for N in (6,12,24,48,96):
    th=np.linspace(1,2,N); pr=1.; y=2*th-pr            # v=2 th x - x^2/2, best use at price p
    A=[];bb=[]
    for i in range(N):
        for j in range(N):
            if i!=j: r=np.zeros(N); r[i]=1; r[j]=-1; A.append(r); bb.append((2*th[i]*y[i]-y[i]**2/2)-(2*th[i]*y[j]-y[j]**2/2))   # T_i-T_j <= v_i(y_i)-v_i(y_j)
    c=np.zeros(N); c[-1]=1; c[0]=-1; hi=linprog(-c,A_ub=A,b_ub=bb,A_eq=[np.eye(N)[0]],b_eq=[pr*y[0]],bounds=[(None,None)]*N); lo=linprog(c,A_ub=A,b_ub=bb,A_eq=[np.eye(N)[0]],b_eq=[pr*y[0]],bounds=[(None,None)]*N)
    base=pr*(y[-1]-y[0]); print(f"C. {N} types, linear program over all contracts: fixed part of the last type against the first lies between {lo.fun-base+0:.4f} and {-hi.fun-base:.4f}")
# D. 79.46(iii): can any contract beat one offer for each class when types are few? search for a violation of 'exactly if' without a continuum
found=0; tot=0
for _ in range(400):
    N=int(rng.integers(2,6)); th=np.sort(rng.uniform(1,2,N)); pr=1.; y=2*th-pr; V=lambda t,x: 2*t*x-x*x/2; g=rng.uniform(0,.3,N); ph=rng.normal(0,.5,N)
    A=[];bb=[]
    for i in range(N):
        for j in range(N):
            if i!=j: r=np.zeros(N); r[i]=1;r[j]=-1; A.append(r); bb.append(V(th[i],y[i])-pr*y[i]-V(th[i],y[j])+pr*y[j])   # in fixed parts F_i
    r=linprog(-np.ones(N),A_ub=A or None,b_ub=bb or None,bounds=[(None,ph[i]+g[i]) for i in range(N)])
    one=N*(ph+g).min(); tot+=1; found+=(-r.fun>=ph.sum()-1e-9) and one<ph.sum()-1e-9
print(f"D. few types far apart, any contract against one offer for each class: a contract with different fixed parts does it and one offer does not in {found} of {tot} cases")
# E. figures checked with another library
from scipy.stats import binom
print("E. safe numbers",[next(n for n in range(5,400) if binom.sf(4,n,s_)>=.9) for s_ in (.1,.2,.4)],"assembly n=101, d=0.05",round(binom.cdf(50,101,.55),4))
# F. 79.35 with ties, zero use and one household
b=0
for _ in range(2000):
    I=int(rng.integers(1,6)); a=rng.uniform(1,5,I); s_=rng.uniform(.2,2,I); m=rng.uniform(0,1,I)*a; x=(a-m)/s_
    f=lambda p: np.maximum((a-p)/s_,0).sum()-x.sum()
    p=brentq(f,m.min()-1e-9,m.max()+1e-9) if m.max()>m.min() else m[0]; y=np.maximum((a-p)/s_,0); W=lambda z: a*z-s_*z*z/2; b+=(W(y)-W(x)-p*(y-x)<-1e-8).any()
print(f"F. one price, same total, corner cases: {b} violations; time {time.time()-T0:.0f} s")
