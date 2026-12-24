"""Theorem 67.22: records that accumulate. Firms pay (p_t - p_{t-1}) q_{t-1} for ever; everybody foresees prices; quadratic values and costs."""
import numpy as np
rng=np.random.default_rng(77);w=[0,0,0,0,1e9,1e9];skip=used=0
for _ in range(3000):
    n,F,T=int(rng.integers(2,6)),int(rng.integers(1,4)),60;dl=rng.uniform(.5,.97);b=rng.uniform(.3,3,n);a=rng.uniform(3,8,n);h=rng.uniform(.2,2,F)
    g=np.cumsum(-rng.uniform(0,.12,(T,F))*(rng.random((T,F))<.6),0)+rng.uniform(1.5,4,F);C=np.cumsum(-rng.uniform(0,.05,(T,F)),0)   # costs fall over time: C+gQ+hQ^2/2
    # competitive price of each year without payments
    pc=((a/b).sum()+(g/h).sum(1))/((1/b).sum()+(1/h).sum())
    # posted price with payments: discounted mean of future competitive prices (constant after T)
    p=np.zeros(T);p[-1]=pc[-1]
    for t in range(T-2,-1,-1):p[t]=(1-dl)*pc[t]+dl*p[t+1]
    th=dl/(1-dl);eff=p-th*(np.r_[p[1:],p[-1]]-p);w[0]=max(w[0],abs(eff-pc).max())
    q=(a-eff[:,None])/b;Q=(eff[:,None]-g)/h
    if q.min()<0 or Q.min()<0:skip+=1;continue              # quantities must not be negative
    used+=1;w[1]=max(w[1],abs(q.sum(1)-Q.sum(1)).max())
    # independent check of optimality: one-shot deviations of a buyer never pay, computed from all payments
    dp=np.r_[0,np.diff(p)];rec=lambda q:np.cumsum(np.r_[0,dp[1:]*q[:-1]])
    disc=dl**np.arange(T);disc[-1]/=1-dl
    U=lambda q,i:(a[i]*q-b[i]*q*q/2-p*q+rec(q))
    for i in range(n):
        base=(disc*U(q[:,i],i)).sum()
        for _ in range(6):
            t=int(rng.integers(0,T));z=q[:,i].copy();z[t]+=rng.normal();w[2]=max(w[2],(disc*U(z,i)).sum()-base)
        fl=U(q[:,i],i)
        for t in range(1,T):w[4]=min(w[4],(disc[t:]*fl[t:]).sum()/disc[t:].sum()-fl[t-1])
    PF=lambda Q,f:p*Q-(C[:,f]+g[:,f]*Q+h[f]*Q*Q/2)-rec(Q)
    for f in range(F):
        fl=PF(Q[:,f],f)
        for t in range(1,T):w[5]=min(w[5],(disc[t:]*fl[t:]).sum()/disc[t:].sum()-fl[t-1])
print('economies used',used)
print('effective price minus competitive price %.1e; excess demand %.1e; best deviation of a buyer %.1e'%tuple(w[:3]))
print('mean flow from any year on minus the flow of the year before: persons %.1e, firms %.1e (smallest)'%(w[4],w[5]))
