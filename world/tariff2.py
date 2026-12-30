"""Theorems 79.35 and 79.36: one price at which total use does not change, and a reform that measures its own gain."""
import numpy as np, time
T0=time.time(); rng=np.random.default_rng(7935)
bands=[(4104,171),(5112,780),(6899,1740),(5239,1790),(983,428),(238,191)]
def pts(i,h,e):
    m=1000*e/h; lo,hi=[(0,100),(100,200),(200,300),(300,400),(400,500),(500,None)][i]; u=(np.arange(200)+.5)/200
    if hi is None: return lo-(m-lo)*np.log(1-u),h/200
    r=(m-lo)/(hi-lo); return lo+(hi-lo)*u**(1/r-1),h/200
X=np.concatenate([pts(i,h,e)[0] for i,(h,e) in enumerate(bands)]); w=np.concatenate([np.full(200,h/200) for h,e in bands])
m=np.where(X<=200,93.3,np.where(X<=400,187.9,280.6))
D=lambda p,e: X*(m/p)**e
def gain(p,e): F=lambda q: X*m**e*q**(1-e)/(1-e); return F(m)-F(p)-X*(m-p)
def clear(e):
    a,b=93.3,280.6
    for _ in range(200):
        c=(a+b)/2
        if ((D(c,e)-X)*w).sum()>0: a=c
        else: b=c
    return (a+b)/2
print("one price at which total use stays the same (won per kWh before tax); nobody loses; company, cost and environment unchanged")
for nm,E in [("0.1",[np.full(X.size,.1)]),("0.2",[np.full(X.size,.2)]),("0.3",[np.full(X.size,.3)]),("0 to 0.4 by lot",[rng.uniform(0,.4,X.size) for _ in range(20)]),("0 to 0.6 by lot",[rng.uniform(0,.6,X.size) for _ in range(20)])]:
    O=[]
    for e in E:
        p=clear(e); g=gain(p,e); O.append((p,12*(g*w).sum()/1e6,np.average(g,weights=w),g.min(),np.average(abs(D(p,e)-X),weights=w)/np.average(X,weights=w)*100,((D(p,e)-X)*w).sum()/(X*w).sum()))
    O=np.array(O); print(f"  response {nm}: price {O[:,0].mean():.1f}, gain {O[:,1].mean():.0f} billion a year ({O[:,1].min():.0f} to {O[:,1].max():.0f}), per household and month {O[:,2].mean():.0f} won, least {O[:,3].min():.2f}, use that moves {O[:,4].mean():.1f}%, change of total use {abs(O[:,5]).max():.0e}")
print("\nmeasured, not assumed: price moved from the old one to the new one in N equal steps, only use is read off")
for ee in (.1,.2,.3):
    e=np.full(X.size,ee); p=clear(e); G=12*(gain(p,e)*w).sum()/1e6
    for N in (1,2,4,8,12):
        lo=hi=0
        for j in range(1,N+1):
            a=m+(p-m)*(j-1)/N; b=m+(p-m)*j/N; lo=lo+(a-b)*(X*(m/a)**ee-X); hi=hi+(a-b)*(X*(m/b)**ee-X)
        L=12*(lo*w).sum()/1e6; H=12*(hi*w).sum()/1e6; print(f"  response {ee}, N={N:2d}: gain between {L:6.1f} and {H:6.1f} billion, true {G:6.1f}")
# attacks: random strictly concave worths v'(x) falling, demands on a fine grid of marginal worths
bad=[0]*6; n1=0; mxgap=0
for _ in range(4000):
    n=int(rng.integers(2,8)); K=60
    M=np.sort(rng.uniform(0,10,(n,K)),axis=1)[:,::-1]           # marginal worth of unit 1..K, distinct
    x0=rng.integers(5,40,n); mm=np.array([rng.uniform(M[i,x0[i]],M[i,x0[i]-1]) for i in range(n)])  # old marginal prices with best choice x0
    tot=x0.sum(); allv=np.sort(M.ravel())[::-1]; p=(allv[tot-1]+allv[tot])/2
    x1=(M>p).sum(1); V=np.concatenate([np.zeros((n,1)),np.cumsum(M,1)],1); I=np.arange(n)
    g=V[I,x1]-p*(x1-x0)-V[I,x0]
    bad[0]+=(g<-1e-9).any(); bad[1]+=x1.sum()!=tot; bad[2]+=abs((p*(x1-x0)).sum())>1e-9
    y=rng.multinomial(tot,rng.dirichlet(np.ones(n))); y=np.minimum(y,K)
    if y.sum()==tot: bad[3]+=V[I,y].sum()>V[I,x1].sum()+1e-9
    N=int(rng.integers(1,9)); lo=np.zeros(n);hi=np.zeros(n)
    for j in range(1,N+1):
        a=mm+(p-mm)*(j-1)/N; b=mm+(p-mm)*j/N; xa=(M>a[:,None]).sum(1); xb=(M>b[:,None]).sum(1); lo+=(a-b)*(xa-x0); hi+=(a-b)*(xb-x0)
    bad[4]+=((g<lo-1e-9)|(g>hi+1e-9)).any(); bad[5]+=(abs(hi-lo-(mm-p)*(x1-x0)/N)>1e-9).any(); n1+=n
print(f"\nattack: {n1} households in 4000 economies; violations: loss {bad[0]}, total use {bad[1]}, balance {bad[2]}, better division {bad[3]}, bounds {bad[4]}, width {bad[5]}; time {time.time()-T0:.0f} s")
