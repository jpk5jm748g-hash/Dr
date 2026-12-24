"""Theorem 67.23: living records with surprises, changing tastes, different beliefs, a single seller and firms that fail."""
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(314)
def protection():
    w=1e9
    for _ in range(4000):                                  # any price path (random walk, jumps), goods bought and hours sold, tastes and conduct arbitrary
        K,T=int(rng.integers(1,5)),30;p=np.abs(np.cumsum(rng.normal(0,.3,(T,K))*(1+9*(rng.random((T,K))<.05)),0)+rng.uniform(1,4,K));q=rng.uniform(0,3,(T,K))*np.where(rng.random(K)<.4,-1,1)
        owed=np.r_[0,np.cumsum(((p[1:]-p[:-1])*q[:-1]).sum(1))]
        cost=(p*q).sum(1)-owed                              # net cost of year t
        same=(p[1:]*q[:-1]).sum(1)-owed[1:]                 # last year's trades today
        w=min(w,-abs(same-cost[:-1]).max())
    print('last year\'s trades cost the same net amount on 4000 arbitrary price paths, largest difference %.1e'%-w)
def beliefs():
    worst=0;v=0
    for _ in range(20000):
        n,F=int(rng.integers(2,8)),int(rng.integers(1,5));b=rng.uniform(.3,3,n);a=rng.uniform(4,8,n);h=rng.uniform(.2,2,F);g=rng.uniform(.5,2,F)
        ei,ef=rng.normal(0,.3,n),rng.normal(0,.3,F)          # value put on the record of one unit, different for everybody
        p=((( a+ei)/b).sum()+((g+ef)/h).sum())/((1/b).sum()+(1/h).sum());q=(a+ei-p)/b;Q=(p-ef-g)/h
        if min(q.min(),Q.min())<0:continue
        W=lambda q,Q:(a*q-b*q*q/2).sum()-(g*Q+h*Q*Q/2).sum();ps=((a/b).sum()+(g/h).sum())/((1/b).sum()+(1/h).sum());L=W((a-ps)/b,(ps-g)/h)-W(q,Q)
        wt=np.r_[1/b,1/h];e=np.r_[ei,ef];c=(wt*e).sum()/wt.sum();B=.5*(wt*(e-c)**2).sum();v+=L>B+1e-10;worst=max(worst,L/B)
    print('different beliefs: bound violated',v,'; loss relative to the bound at most %.6f'%worst)
def seller():
    d,al,c,T=.9,5.,1.,120;D=lambda x:np.maximum(al-x,0);p_=3.;Q_=D(p_);W=d**np.arange(T);W[-1]/=1-d;th=d/(1-d)
    def value(p):                                            # posted prices, constant after T; buyers foresee
        nx=np.r_[p[1:],p[-1]];e=p-th*(nx-p);Q=D(e);ch=np.r_[p[0]-p_,np.diff(p)];rec=np.cumsum(ch*np.r_[Q_,Q[:-1]]);return (W*((p-c)*Q-rec)).sum(),e
    lasting=((2-c)*D(2.)-(2.-p_)*Q_)/(1-d);best=value(np.full(T,2.))[0];m=-1e9
    for _ in range(4000):
        k=rng.integers(1,T);p=np.full(T,2.)+rng.normal(0,rng.choice([.01,.1,.5]))*(np.arange(T)>=k)+rng.normal(0,rng.choice([.001,.01,.05]),T)*(rng.random()<.5);m=max(m,value(p)[0]-best)
    r=minimize(lambda p:-value(p)[0],np.full(T,2.7),method='L-BFGS-B',options=dict(maxiter=20000,maxfun=10**7))
    print('single seller, accumulated records: value of price 2 %.6f, formula %.6f, best of 4000 other paths minus it %.1e; optimizer from 2.7: value %.6f, effective price %.4f to %.4f'%(best,lasting,m,-r.fun,value(r.x)[1][:60].min(),value(r.x)[1][:60].max()))
def fund():
    d=.95;r=1/d-1;bad=0
    for _ in range(300):                                     # price changes are settled once at present value; firms vanish at random
        T,F=80,30;owed=np.zeros(T+1);A=0.;alive=np.ones(F,bool);phi=.05
        due=0.;ok=1e9;inn=0.
        for t in range(T):
            x=rng.normal(0,1,F)*alive;fail=(np.abs(x).cumsum()<=phi*np.abs(x).sum());pos=x>0
            got=(x*(~(fail&pos)))/(1-d);short=(x*(fail&pos)).sum()/(1-d);levy=short     # collected from the others in the same year
            due+=x.sum();A=(A)*(1+r)+got.sum()+levy-due;ok=min(ok,A-due*d/(1-d));bad=max(bad,abs(A-due*d/(1-d)))
            alive&=rng.random(F)>.05
    print('fund after settlement at present value: assets minus value of all later payments, largest %.1e'%bad)
if __name__=='__main__':protection();beliefs();seller();fund()
