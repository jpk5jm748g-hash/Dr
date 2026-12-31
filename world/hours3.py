"""Theorems 79.40 and 79.43: what wrong costs cost, and everyone in every life."""
import numpy as np, time
T0=time.time(); rng=np.random.default_rng(7942)
bands=[(4104,171),(5112,780),(6899,1740),(5239,1790),(983,428),(238,191)]
def pts(i,h,e):
    m=1000*e/h; lo,hi=[(0,100),(100,200),(200,300),(300,400),(400,500),(500,None)][i]; u=(np.arange(200)+.5)/200
    if hi is None: return lo-(m-lo)*np.log(1-u),h/200
    r=(m-lo)/(hi-lo); return lo+(hi-lo)*u**(1/r-1),h/200
X=np.concatenate([pts(i,h,e)[0] for i,(h,e) in enumerate(bands)]); w=np.concatenate([np.full(200,h/200) for h,e in bands])
m=np.where(X<=200,93.3,np.where(X<=400,187.9,280.6)); Q=(X*w).sum()
MG=np.array([93.3,187.9,280.6]); PG=np.array([(X*w)[m==g].sum()/Q for g in MG]); mb=PG@MG; sm=np.sqrt(PG@(MG-mb)**2)

def g1(m,c,e):
    F=lambda q: m**e*q**(1-e)/(1-e); return F(m)-F(c)-(m-c)
B=lambda x: np.where(x<=200,910+93.3*x,np.where(x<=400,1600+93.3*200+187.9*(x-200),7300+93.3*200+187.9*200+280.6*(x-400)))
mr=lambda x: np.where(x<=200,93.3,np.where(x<=400,187.9,280.6))
print("(1) share s of use in the dear hours: s(1-s) against its value at 41.3 percent")
for s in (.3,.391,.4,.413,.5,.548,.559,.6,.7): print(f"  s={s}: {s*(1-s)/(.413*.587):.3f}")
print("\n(2) posted difference between dear and cheap hours against the true one, same mean; advantage over one price, billion won a year")
s=.413; seas=[("spring, autumn",5,140.7,94.1),("summer, winter",7,188.8,107.0)]
def tot(J,post,true,e): return sum(J[g,k]*(g1(MG[g],post[k],e)+(post[k]-true[k])*((MG[g]/post[k])**e-1)) for g in range(3) for k in range(2))
J=np.outer(PG,[s,1-s])
for e in (.1,.2,.3):
    for d in (10,26.6,40.9,60,81.8):
        O=[]
        for n,mo,a,b in seas:
            cb=s*a+(1-s)*b; tr=(cb+(1-s)*d,cb-s*d); f=tot(J,(cb,cb),tr,e); O+= [mo*Q*(tot(J,(a,b),tr,e)-f)/1e6, mo*Q*(tot(J,tr,tr,e)-f)/1e6]
        print(f"  response {e}, true difference {d}: tariff as posted {O[0]:.1f} (spring, autumn) and {O[2]:.1f} (summer, winter); prices at the true cost {O[1]:.1f} and {O[3]:.1f}")
bad=[0]*3
for _ in range(5000):
    n=int(rng.integers(2,8));K=int(rng.integers(2,6));x=rng.uniform(.2,3,(n,K));be=rng.uniform(.01,.2);mi=rng.uniform(1,5,n);c=rng.uniform(1,5,K);h=rng.uniform(1,5,K);q=rng.uniform(1,5)
    def W(p): z=be*x*(mi[:,None]-p); return (z*(mi[:,None]-c)-z**2/(2*be*x)).sum()
    ch=(x.sum(0)@(h-c)**2); cq=(x.sum(0)@(c-q)**2)
    bad[0]+=abs(W(c)-W(h)-.5*be*ch)>1e-8; bad[1]+=((W(h)>W(q))!=(ch<cq))and abs(ch-cq)>1e-9
    s0=x[:,0].sum()/x.sum(); z=np.r_[1,0]; d,dh=rng.uniform(0,2,2); N=x.sum(); S=be/2*N*s0*(1-s0); v=lambda D: .5*be*N*(s0*((1-s0)*(D-d))**2+(1-s0)*(s0*(D-d))**2); bad[2]+=abs((v(0)-v(dh))-S*dh*(2*d-dh))>1e-9
print("  random tables: violations",bad)
print("\n(3) lives that change: the old tariff stays open, one offer F+px for each class")
def clear(e):
    a,b=93.3,280.6
    for _ in range(100):
        c=(a+b)/2
        if ((X*(m/c)**e-X)*w).sum()>0: a=c
        else: b=c
    return (a+b)/2
def least(ph,g,wt):   # least offer at which the supplier does not lose on average
    best=ph.max()
    a=ph+g
    for t in np.unique(a):
        k=a>=t-1e-9; F=max((ph*wt)[k].sum()/wt[k].sum(), np.max(a[a<t-1e-9],initial=-np.inf)+1e-6)
        if F<=t+1e-9: best=min(best,F)
    k=a>=best-1e-9; return best,(g*wt)[k].sum()/(g*wt).sum(),wt[k].sum()/wt.sum()
for e in (.2,):
    p=clear(e); gs=X*g1(m,p,e); st=(gs*w).sum()/w.sum()
    for up,sg in ((.2,.05),(.2,.1),(.2,.2),(.2,.3)):
        need=0; got=0; al=0; allg=0
        for i in range(0,1200,8):
            y=X[i]*(1+up)*np.exp(sg*rng.normal(size=400)-sg**2/2); ph=B(y)-p*y; g=y*g1(mr(y),p,e); wt=np.ones(400)/400
            need+=w[i]*max(0,ph.mean()-(ph+g).min()) - w[i]*0; f=least(ph,g,wt); got+=w[i]*f[1]*g.mean(); allg+=w[i]*g.mean()
        W=w[::8].sum(); need/=W; print(f"  response {e}, use up by {up:.0%} on average with spread {sg:.0%}: break-even offers reach {got/allg:.0%} of the gain of the changed; to reach all of it {need:.0f} won a month for each changed household, paid from the gains of the others ({st:.0f} each) if at most {st/(st+need):.1%} of all have changed")
    ph=B(X)-p*X; f=least(ph,gs,w); nd=np.average(ph,weights=w)-(ph+gs).min(); print(f"  newcomers without any past, use as in the population: break-even offer reaches {f[1]:.1%}; all of it needs {nd:.0f} won a month each, possible up to a share of {st/(st+nd):.1%} newcomers")
bad=[0]*5
for _ in range(6000):
    n=int(rng.integers(3,30)); E=int(rng.integers(1,5)); cl=rng.integers(0,E,n); ph=rng.normal(0,rng.choice([.1,1,3]),n); g=rng.exponential(1,n)
    F=np.zeros(E)
    for k in range(E):
        i=cl==k
        if i.any(): F[k]=least(ph[i],g[i],np.ones(i.sum()))[0]
    keep=ph+g>=F[cl]-1e-9; hh=np.where(keep,ph+g-F[cl],0); bad[0]+=(hh<-1e-8).any(); bad[1]+=sum((F[k]-ph[(cl==k)&keep]).sum()<-1e-6*n for k in range(E))>0
    bad[2]+=abs(hh.sum()+(F[cl]-ph)[keep].sum()-g[keep].sum())>1e-7
    M=np.array([(ph+g)[cl==k].min() if (cl==k).any() else 0 for k in range(E)]); ok=(M[cl]-ph).sum()>=0
    T=M-rng.exponential(1,(200,E)); found=((T[:,cl]-ph).sum(1)>=0).any(); bad[3]+=found and not ok
    bad[4]+=ok and ((ph+g-M[cl])<-1e-9).any()
print("  attack on Theorem 79.43: a household below the old tariff",bad[0],", supplier loses in a class",bad[1],", accounts",bad[2],", condition",bad[3]+bad[4])
print(f"time {time.time()-T0:.0f} s")
