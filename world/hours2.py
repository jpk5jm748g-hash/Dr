"""Theorems 79.39, 79.44 and 79.45: what the missing hours can change, records that travel, and why a record must come from before."""
import numpy as np, time
T0=time.time(); rng=np.random.default_rng(7939)
bands=[(4104,171),(5112,780),(6899,1740),(5239,1790),(983,428),(238,191)]
def pts(i,h,e):
    m=1000*e/h; lo,hi=[(0,100),(100,200),(200,300),(300,400),(400,500),(500,None)][i]; u=(np.arange(200)+.5)/200
    if hi is None: return lo-(m-lo)*np.log(1-u),h/200
    r=(m-lo)/(hi-lo); return lo+(hi-lo)*u**(1/r-1),h/200
X=np.concatenate([pts(i,h,e)[0] for i,(h,e) in enumerate(bands)]); w=np.concatenate([np.full(200,h/200) for h,e in bands])
m=np.where(X<=200,93.3,np.where(X<=400,187.9,280.6)); Q=(X*w).sum()
MG=np.array([93.3,187.9,280.6]); PG=np.array([(X*w)[m==g].sum()/Q for g in MG]); mb=PG@MG; sm=np.sqrt(PG@(MG-mb)**2)
print(f"use by price of the last unit: shares {PG.round(3)}, mean {mb:.1f}, spread {sm:.1f} won; use {Q/1e3:.0f} GWh a month")
def g1(m,c,e): # gain per unit of old use when the price goes from m to c, response e
    F=lambda q: m**e*q**(1-e)/(1-e); return F(m)-F(c)-(m-c)
s=.413; seas=[("spring, autumn",5,140.7,94.1),("summer, winter",7,188.8,107.0)]
print("\n(1) real hourly tariff for Korean homes (won per kWh), 41.3% of use in the dear hours; joint use of step and hour unknown")
for n,mo,a,b in seas: cb=s*a+(1-s)*b; print(f"  {n}: mean {cb:.1f}, spread {np.sqrt(s*(1-s))*(a-b):.1f}")
def joint(order):
    J=np.zeros((3,2)); left=s
    for g in order: t=min(left,PG[g]); J[g,0]=t; left-=t
    J[:,1]=PG-J[:,0]; return J
for e in (.1,.2,.3):
    R=[]
    for J in (joint([2,1,0]),np.outer(PG,[s,1-s]),joint([0,1,2])):
        R.append(sum(mo*Q*sum(J[g,k]*g1(MG[g],(a,b)[k],e) for g in range(3) for k in range(2)) for n,mo,a,b in seas)/1e6)
    fl=sum(mo*Q*sum(PG[g]*g1(MG[g],s*a+(1-s)*b,e) for g in range(3)) for n,mo,a,b in seas)/1e6
    J0=rng.dirichlet(np.ones(6),200000)
    print(f"  response {e}: gain a year in billion won: least {R[0]:.0f}, same shape of use {R[1]:.0f}, greatest {R[2]:.0f}; with the mean price in all hours {fl:.0f}")
# formula of the theorem for straight demand, beta = e/mean price
for e in (.2,):
    lo=hi=md=0
    for n,mo,a,b in seas:
        cb=s*a+(1-s)*b; sc=np.sqrt(s*(1-s))*(a-b); be=e/mb; k=.5*be*Q*mo/1e6
        lo+=k*((mb-cb)**2+(sm-sc)**2); hi+=k*((mb-cb)**2+(sm+sc)**2); md+=k*((mb-cb)**2+sm**2+sc**2)
    print(f"  formula, straight demand, response 0.2 at the mean price: {lo:.0f}, {md:.0f}, {hi:.0f}")
print("\n(1b) hour prices against one price at the mean cost, the cost of each hour counted; the joint table should not matter")
for e in (.1,.2,.3):
    O=[]
    for nm,J in (("least",joint([2,1,0])),("same shape",np.outer(PG,[s,1-s])),("greatest",joint([0,1,2]))):
        dd=0
        for n,mo,a,b in seas:
            cb=s*a+(1-s)*b
            H=sum(J[g,k]*g1(MG[g],(a,b)[k],e) for g in range(3) for k in range(2))
            Fl=sum(J[g,k]*(g1(MG[g],cb,e)+(cb-(a,b)[k])*((MG[g]/cb)**e-1)) for g in range(3) for k in range(2)); dd+=mo*Q*(H-Fl)/1e6
        O.append(f"{nm} {dd:.1f}")
    print(f"  response {e}: advantage in billion won a year: "+", ".join(O))
bb=0
for _ in range(3000):
    n=int(rng.integers(2,8));K=int(rng.integers(2,6));x=rng.uniform(.2,3,(n,K));be=rng.uniform(.01,.2);mi=rng.uniform(1,5,n);c=rng.uniform(1,5,K);N=x.sum();cb=(x.sum(0)@c)/N
    H=.5*be*(x*(mi[:,None]-c)**2).sum(); z=be*x*(mi[:,None]-cb); Fl=(z*(mi[:,None]-c)).sum()-(z**2/(2*be*x)).sum(); bb+=abs(H-Fl-.5*be*(x.sum(0)@(c-cb)**2))>1e-8
print(f"  straight demand, 3000 random tables: advantage different from beta X sigma_c^2/2 in {bb}")
print("\n(2) totals kept in each of 24 hours; share of each price group in an hour within delta of its share overall")
def clr(sh,tot,e): # sh group use in this hour
    a,b=93.3,280.6
    for _ in range(100):
        c=(a+b)/2
        if (sh*(MG/c)**e).sum()>tot: a=c
        else: b=c
    return (a+b)/2
for e in (.1,.2,.3):
  p0=clr(PG,1,e); G0=PG@g1(MG,p0,e)
  for d in (.1,.2,.3,.5):
    worst=0
    for t in range(400):
        # deviations +-d on groups, averaging to zero over hours and over groups in each hour
        z=rng.normal(size=(24,3)) if t%2 else np.outer(np.tile([1,-1],12),rng.normal(size=3))
        for _ in range(50): z-=z.mean(0); z-=(z@PG)[:,None]
        z*=d/abs(z).max(); hh=np.ones(24)/24; sh=PG*(1+z)*hh[:,None]
        G=sum((sh[k]*g1(MG,clr(sh[k],hh[k],e),e)).sum() for k in range(24)); worst=max(worst,1-G/G0)
    print(f"  response {e}, delta {d}: at most {100*worst:.2f}% of the gain is lost (theorem for straight demand {100*d*d:.0f}%)")
print("\n(3) attack on Theorem 79.39: quadratic worths with shifting between hours")
bad=[0]*5;n1=0;mn=9
for _ in range(6000):
    n=int(rng.integers(2,8));K=int(rng.integers(2,6));x=rng.uniform(.2,3,(n,K));be=rng.uniform(.01,.2);mi=rng.uniform(1,5,n);c=rng.uniform(1,5,K)
    Ms=[]
    for i in range(n):
        A=rng.normal(size=(K,K))*rng.choice([0,.3]); Ms.append(be*np.diag(x[i])+A@A.T)   # response matrix at least beta*diag(x)
    N=x.sum(); Wm=(x*mi[:,None]).sum()/N; vm=(x*(mi[:,None]-Wm)**2).sum()/N; cb=(x.sum(0)@c)/N; vc=(x.sum(0)@(c-cb)**2)/N
    G=sum(.5*(mi[i]-c)@Ms[i]@(mi[i]-c) for i in range(n)); L=.5*be*N*((Wm-cb)**2+(np.sqrt(vm)-np.sqrt(vc))**2); bad[0]+=G<L-1e-9
    S=sum(Ms); p=np.linalg.solve(S,sum(Ms[i]@np.full(K,mi[i]) for i in range(n))); z=np.array([Ms[i]@(mi[i]-p) for i in range(n)])
    bad[1]+=abs(z.sum(0)).max()>1e-8; G2=sum(.5*(mi[i]-p)@Ms[i]@(mi[i]-p) for i in range(n))
    pi=(x*mi[:,None]).sum(0)/x.sum(0); vp=(x.sum(0)@(pi-Wm)**2)/N; bad[2]+=G2<.5*be*N*(vm-vp)-1e-9
    dl=abs((x/x.sum(0))/(x.sum(1)[:,None]/N)-1).max(); bad[3]+=vp>dl**2*vm+1e-9; n1+=n
    # flat shapes: equality
    x2=np.outer(rng.uniform(.2,3,n),rng.uniform(.2,2,K)); N=x2.sum();Wm=(x2*mi[:,None]).sum()/N; vm=(x2*(mi[:,None]-Wm)**2).sum()/N;cb=(x2.sum(0)@c)/N;vc=(x2.sum(0)@(c-cb)**2)/N
    bad[4]+=abs(.5*be*(x2*(mi[:,None]-c)**2).sum()-.5*be*N*((Wm-cb)**2+vm+vc))>1e-8
print(f"  {n1} households; violations: price list {bad[0]}, totals {bad[1]}, kept totals {bad[2]}, delta {bad[3]}, same shape {bad[4]}")
print("\n(4) records that travel: 200 towns, 40 years of moves, splits, marriages, deaths")
B=lambda x: np.where(x<=200,910+93.3*x,np.where(x<=400,1600+93.3*200+187.9*(x-200),7300+93.3*200+187.9*200+280.6*(x-400)))
v0=0;v1=0;v2=0;ev=0
for _ in range(200):
    n=60; b=list(rng.choice(X,n,p=w/w.sum())); F=[float(B(q)) for q in b]; p=rng.uniform(94,280); S0=sum(F)-p*sum(b)
    for y in range(40):
        for _ in range(12):
            k=rng.integers(4); i=int(rng.integers(len(b))); ev+=1
            if k==0:                       # split: each part keeps what it used and paid
                a,t=rng.uniform(0,1,2); old=(b[i],F[i]); parts=[(a*b[i],t*F[i]),((1-a)*b[i],(1-t)*F[i])]
                for q,f in parts: v1+= f+p*(q-q)>f+1e-9
                b[i],F[i]=parts[0]; b.append(parts[1][0]); F.append(parts[1][1])
            elif k==1 and len(b)>2:        # marriage or death in a household: records add up
                j=(i+1)%len(b); q=b[i]+b[j]; f=F[i]+F[j]; b[i],F[i]=q,f; del b[j]; del F[j]
        x=rng.uniform(0,2,len(b))*np.array(b); R=(np.array(F)+p*(x-np.array(b))).sum()-p*x.sum(); v0+=abs(R-S0)>1e-5*abs(S0)+1e-3
        # sham: any regrouping of the same people
        c=rng.integers(0,5,len(b)); R2=sum(np.array(F)[c==g].sum()+p*(x[c==g].sum()-np.array(b)[c==g].sum()) for g in range(5)); v2+=abs(R2-(R+p*x.sum()))>1e-3
print(f"  {ev} events; violations: supplier {v0}, own old life {v1}, gain from a sham split or marriage {v2}")
print("\n(5) no record at all: Korean households at the price that keeps the total")
for e in (.1,.2,.3):
    a,b=93.3,280.6
    for _ in range(200):
        c=(a+b)/2
        if ((X*(m/c)**e-X)*w).sum()>0: a=c
        else: b=c
    p=(a+b)/2; phi=B(X)-p*X; g=X*g1(m,p,e); tot=(g*w).sum()
    ok=phi.max()<=(phi+g).min(); av=np.average(phi,weights=w); okav=av<=(phi+g).min()
    best=(0,0,0)
    for Fq in np.sort(np.unique(np.concatenate([phi,phi+g]))):
        tk=phi+g>=Fq-1e-9
        if ((Fq-phi)*w)[tk].sum()>=0:
            q=(g*w)[tk].sum()/tot
            if q>best[0]: best=(q,w[tk].sum()/w.sum(),Fq)
    print(f"  response {e}: fixed part that keeps the supplier whole runs from {phi.min():.0f} to {phi.max():.0f} won a month, mean {av:.0f}; greatest gain up to 500 kWh {g[X<=500].max():.0f}, mean gain {tot/w.sum():.0f}; one fixed part for all possible: for each {ok}, on average {okav}; best voluntary single offer is taken by {100*best[1]:.1f}% and brings {100*best[0]:.1f}% of the gain")
print(f"time {time.time()-T0:.0f} s")
