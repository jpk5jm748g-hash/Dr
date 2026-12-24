"""Chapter 67: cartels and any demand, successors of failed firms, auctions of hours, and what a trial is worth."""
import numpy as np
rng=np.random.default_rng(99)
def cartel():
    # equilibrium by backward induction from a last year; nonlinear demands; convex cost
    for nm,x,dG,G in (('demand p^-2, cost 1',lambda Q:Q**-.5,lambda Q:1+0*Q,lambda Q:Q),('demand exp(-p), cost .3',lambda Q:-np.log(Q),lambda Q:.3+0*Q,lambda Q:.3*Q),('linear, rising cost',lambda Q:3-Q,lambda Q:.5+.5*Q,lambda Q:.5*Q+.25*Q*Q)):
        g=np.linspace(.02,2.6,200001);Qc=g[np.argmin(abs(np.where(x(g)>0,x(g),9)-dG(g)))]
        Qm=g[np.argmax(x(g)*g-G(g))];q=np.linspace(Qm*.9,Qc*1.02,2401)
        for d in (.5,.8):
            P=x(q);W=-G(q)/(1-d)*1.;n=len(q)            # last period: price constant afterwards
            M=np.tril(np.full((1,1),1.))
            for it in range(400):
                pol=np.empty(n,int);val=np.empty(n)
                for k in range(0,n,400):
                    A=(q[None,:]-q[k:k+400,None])*P/(1-d)-G(q)+d*W;pol[k:k+400]=A.argmax(1);val[k:k+400]=A.max(1)
                Pn=(1-d)*x(q)+d*P[pol];e=abs(Pn-P).max()+abs(val-W).max();P,W=.5*P+.5*Pn,.5*W+.5*val
                if e<1e-7:break
            i=np.argmin(abs(q-Qm));L=[]
            for _ in range(200):i=pol[i];L.append(x(q[i])-dG(q[i]))
            print('cartel,',nm,'discount',d,': price less marginal cost: monopoly %.3f, years 1,3,5,10,200:'%(x(Qm)-dG(Qm)),np.round([L[k] for k in(0,2,4,9,199)],3))
def successors():
    bad=0;w=1e9
    for _ in range(20000):
        p0,Q,c0=rng.uniform(1,3),rng.uniform(.5,2),rng.uniform(.2,.95);T=int(rng.integers(1,30));p=p0*np.exp(np.cumsum(rng.normal(-.02,.2,T)));owed=((p-np.r_[p0,p[:-1]])*Q).sum();c=c0*p0*np.exp(-rng.uniform(0,1))
        w=min(w,p[-1]*Q-c*Q-owed-(p0*Q-c0*p0*Q))
    print('successor: profit from the old trades after all payments minus the old profit, smallest %.1e'%w,'; surcharge at 3 percent failures: all lost %.3f, a tenth lost %.3f'%(.96*.03/.04,.96*.03*.1/.04))
def auction():
    for m in (2,5,10,30):
        o=np.sort(np.minimum(rng.lognormal(-.6,.35,(200000,m)),1),1);print('auction of hours, %d bidders: best offer %.3f, fund receives %.3f, shortfall %.3f'%(m,o[:,-1].mean(),o[:,-2].mean(),(o[:,-1]-o[:,-2]).mean()))
def trial():
    g,r,d,rho,sig,L=.025,.04,.15,.012,.287,8;q=(1+g)/(1+r);z=(1-d)/(1+g)
    t=np.arange(4000);S=1-z**np.maximum(t-L,0)
    for lam in(1.,1.3,2.):
        for e in(.11,):
            gain=(q**t*((1-sig)*((1+S)**e-1)-lam*rho)).sum();K=lam*rho/(1-q)
            for al,pw in((.05,.8),(.05,.3)):
                C=6.4/2600*lam;T=15;p=(C+al*q**T*K)/(pw*q**T*gain+al*q**T*K)
                print('trial: cost factor %.1f, chance to find it %.1f, effect %.3f: gain of doubling research for good %.2f years of output, cost if useless %.2f, trial %.4f; worth it if that effect has a chance of at least %.1f%%'%(lam,pw,e,gain,K,C,100*p))
if __name__=='__main__':cartel();successors();auction();trial()
