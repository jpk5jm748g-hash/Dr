"""Theorems 79.37 and 79.38: many hours, any tastes, money not worth the same for all.
Tastes: CES with subsistence amounts (income effects as strong as one likes)."""
import numpy as np, time
from scipy.optimize import root, minimize
rej=0; np.seterr(all='ignore'); T0=time.time(); rng=np.random.default_rng(7937)
class H:
    def __init__(s,K):
        s.K=K; s.a=rng.dirichlet(np.ones(K+1)*rng.uniform(.5,3)); s.sg=rng.choice([.3,.6,1.0000001,1.7]); s.x0=rng.uniform(.5,5,K); s.m0=rng.uniform(1,30)
        s.c=np.append(s.x0*rng.uniform(0,.8,K),s.m0*rng.uniform(0,.5))
        z=np.append(s.x0,s.m0)-s.c; g=(s.a/z)**(1/s.sg); s.p0=g[:-1]/g[-1]      # old marginal worths: x0 is the best choice at p0
    def u(s,x,m):
        z=np.append(x,m)-s.c; r=1-1/s.sg; return (np.sum(s.a**(1/s.sg)*z**r))**(1/r)
    def P(s,p): q=np.append(p,1.); return np.sum(s.a*q**(1-s.sg))**(1/(1-s.sg))
    def dem(s,p,I): q=np.append(p,1.); y=s.c+s.a*q**(-s.sg)*(I-s.c@q)*s.P(p)**(s.sg-1); return y[:-1],y[-1]
    def E(s,p,u): q=np.append(p,1.); return s.c@q+u*s.P(p)
    def dI(s,p): q=np.append(p,1.); return (s.a*q**(-s.sg)*s.P(p)**(s.sg-1))[:-1]
bad=dict(loss=0,step=0,lower=0,upper=0,width=0,eq=0,pareto=0,total=0,profit=0,loss2=0); n1=n2=eqs=0; tight=[]; kmax=0; worst=0
def solve(hs,X0,cost=None):
    K=hs[0].K
    def ex(lp):
        p=np.exp(lp); Y=sum(h.dem(p,h.m0+p@h.x0)[0] for h in hs)
        return (Y-X0)/X0 if cost is None else p/cost(Y)-1
    for t in range(6):
        r=root(ex,np.log(np.mean([h.p0 for h in hs],0))+(0 if t==0 else rng.normal(0,.5,K)),method='hybr',tol=1e-12)
        if r.success and abs(r.x).max()<25 and abs(ex(r.x)).max()<1e-8:
            p=np.exp(r.x); D=[h.dem(p,h.m0+p@h.x0) for h in hs]; M0=sum(h.m0 for h in hs); Z=sum(y for y,_ in D)-X0
            # a root counts only if the market for money clears too (at huge prices the first test is met by nothing)
            if cost is not None or abs(sum(m for _,m in D)-M0)<1e-7*M0: return p
            global rej; rej+=1
def measure(h,p,N):
    d=p-h.p0; u0=h.u(h.x0,h.m0); us=[u0]; ys=[h.x0]
    for j in range(1,N+1):
        q=h.p0+d*j/N; y,m=h.dem(q,h.m0+q@h.x0); us.append(h.u(y,m)); ys.append(y)
    g=np.array([-(d@(y-h.x0)) for y in ys]); L=g[:-1].sum()/N; U=g[1:].sum()/N
    CV=h.m0+p@h.x0-h.E(p,u0); EV=h.E(h.p0,us[-1])-h.m0-h.p0@h.x0
    k=max(abs(d@h.dI(h.p0+d*s)) for s in np.linspace(0,1,401))*1.0005+1e-12
    return np.array(us),L,U,CV,EV,k,g
while T0+400>time.time() and n1<20000:
    K=int(rng.integers(1,5)); n=int(rng.integers(2,7)); hs=[H(K) for _ in range(n)]; X0=sum(h.x0 for h in hs)
    # any price
    q=np.exp(rng.normal(0,1,K))
    for h in hs:
        y,m=h.dem(q,h.m0+q@h.x0)
        if h.m0+q@h.x0>h.c@np.append(q,1): bad['loss']+=h.u(y,m)<h.u(h.x0,h.m0)*(1-1e-10)
    p=solve(hs,X0)
    if p is None: continue
    eqs+=1; Y=[h.dem(p,h.m0+p@h.x0) for h in hs]
    bad['eq']+=abs(sum(y for y,_ in Y)-X0).max()>1e-6 or abs(sum(m for _,m in Y)-sum(h.m0 for h in hs))>1e-6
    # look for a better division of the same totals: sum of small trades weighted by worths at the point
    for _ in range(20):
        dz=rng.normal(0,.05,(n,K+1)); dz-=dz.mean(0); ok=all((np.append(*Y[i])+dz[i]>hs[i].c).all() for i in range(n))
        if ok: bad['pareto']+=all(hs[i].u(Y[i][0]+dz[i][:-1],Y[i][1]+dz[i][-1])>hs[i].u(*Y[i])+1e-10 for i in range(n))
    N=int(rng.integers(1,13))
    for h in hs:
        us,L,U,CV,EV,k,g=measure(h,p,N); n1+=1; assert np.isfinite([L,U,CV,EV,k]).all(); e=np.exp(min(k*(1+1/N),600)); t=1e-7*(1+abs(U)); tight.append((k,L,U,CV,EV,N))
        bad['step']+=(np.diff(us)<-1e-9*us[0]).any(); bad['lower']+=min(CV,EV)<L/e-t; bad['upper']+=max(CV,EV)>U*e+t; bad['width']+=abs(U-L-g[-1]/N)>1e-9*(1+U)
        kmax=max(kmax,k)
    # totals free, cost and damage convex: C(X)=sum (a X + b X^2/2) + (sum X)^2 e/2
    A=rng.uniform(.1,2,K); b=rng.uniform(0,.3,K); ee=rng.uniform(0,.05); C=lambda X:A@X+b@X**2/2+ee*X.sum()**2/2; mc=lambda X:A+b*X+ee*X.sum()
    p=solve(hs,X0,mc)
    if p is None: continue
    n2+=1; Y=[h.dem(p,h.m0+p@h.x0) for h in hs]; X=sum(y for y,_ in Y); bad['profit']+=p@(X-X0)-(C(X)-C(X0))<-1e-7; bad['loss2']+=any(hs[i].u(*Y[i])<hs[i].u(hs[i].x0,hs[i].m0)*(1-1e-10) for i in range(n))
print(f"{eqs} economies with 1 to 4 hours and 2 to 6 households, {n1} households, {n2} economies with free totals; violations {bad}; largest kappa {kmax:.2f}; false roots rejected {rej}; time {time.time()-T0:.0f} s")
A=np.array(tight); w=A[:,0]<.5
print("households with kappa below 0.5: %d; exact measures outside [L,H] itself (theorem allows this): %d; largest |V-V'|/V %.2f"%(w.sum(),((A[w,3:5].min(1)<A[w,1]-1e-7)|(A[w,3:5].max(1)>A[w,2]+1e-7)).sum(),np.max(abs(A[w,3]-A[w,4])/(A[w,3]+1e-9)*(A[w,3]>1e-4))))
print("\nKorean tariff: factor by which the bounds widen if of one won more at most the share b goes to electricity (N=12, price 175)")
for b in (.01,.03,.05): print("  b=%.2f:"%b,", ".join("old price %.1f: %.1f%%"%(m,100*(np.exp(b*abs(175-m)/min(m,175)*(1+1/12))-1)) for m in (93.3,187.9,280.6)))
