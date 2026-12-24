"""All markets at once: any number of price-setting sellers, income effects, old terms kept, measured top-up and full charge."""
import numpy as np
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(6713)
gx,gw=np.polynomial.legendre.leggauss(40)
def run():
    stat=dict(eff=0,br=0,fund=9.,low=9.,pay=-9.,n=0,skip=0,slope=-9.,mis=0)
    for _ in range(400):
        N,K=int(rng.integers(2,6)),int(rng.integers(1,5));a=rng.dirichlet(np.ones(K+1)*2,N)+.03;s=rng.uniform(.4,3,N);s[abs(s-1)<.06]=1.1
        c=rng.uniform(.3,1.,K);k2=rng.uniform(0,.05,K);p0=(c)*rng.uniform(1.2,2.5,K);I=rng.uniform(3,10,N)
        def dem(p,inc):
            P=np.r_[p,1.];x=a*P**(-s[:,None]);return x*(inc/(x@P))[:,None]
        x0=dem(p0,I);Q0=x0.sum(0)[:K];th=rng.dirichlet(np.ones(N));G=lambda Q:c*Q+k2*Q*Q/2;G0=G(Q0)*rng.uniform(1,1.2,K)   # reform does not raise cost
        inc=lambda p,F:x0[:,:K]@p+x0[:,K]+th*F
        D=lambda p,F:dem(p,inc(p,F)).sum(0)[:K]
        p=p0.copy();F=0.
        for it in range(5000):                                    # competitive equilibrium with incomes from records
            Q=D(p,F);pn=.5*p+.5*(c+k2*Q);Fn=(pn*(Q-Q0)-G(Q)+G0).sum();e=abs(pn-p).max()+abs(Fn-F);p,F=pn,.5*F+.5*Fn
            if e<1e-13:break
        if e>1e-9:stat['skip']+=1;continue
        # payoff of k under the rule, before the charge, relative to the old profit
        def A(k,z,P,F):
            q=P.copy();q[k]=z;Qk=D(q,F)[k];h=(p0[k]-z)/2;m=(p0[k]+z)/2;T=0.
            for u,w in zip(gx,gw):
                q[k]=m+h*u;T+=w*h*(D(q,F)[k]-Q0[k])
            return z*(Qk-Q0[k])+T-G(Qk)[k]+G0[k]
        ok=True
        for k in range(K):
            zz=np.linspace(.2*p[k],3*max(p0[k],p[k]),60);d=[];
            for z in zz:
                q=p.copy();q[k]=z;d.append(D(q,F)[k])
            if np.diff(d).max()>=0:ok=False
        if not ok:stat['mis']+=1
        for k in range(K):
            r=minimize_scalar(lambda z:-A(k,z,p,F),bounds=(.2*p[k],3*max(p0[k],p[k])),method='bounded',options=dict(xatol=1e-10));stat['br']=max(stat['br'],abs(r.x-p[k])/p[k])
            # at other prices of the others the best answer still is price = marginal cost, and nothing is left after the charge
            q=p*rng.uniform(.8,1.3,K);r=minimize_scalar(lambda z:-A(k,z,q,F),bounds=(.2*p[k],3*max(p0[k],p[k])),method='bounded',options=dict(xatol=1e-10));q2=q.copy();q2[k]=r.x;stat['eff']=max(stat['eff'],abs(r.x-(c+k2*D(q2,F))[k])/r.x)
            for z in rng.uniform(.4*p[k],2*p0[k],5):stat['pay']=max(stat['pay'],A(k,z,q,F)+r.fun)
        x=dem(p,inc(p,F));rr=(s-1)/s;ut=lambda x:((a**(1/s)[:,None]*x**rr[:,None]).sum(1))**(1/rr);stat['low']=min(stat['low'],(ut(x)/ut(x0)).min()-1);stat['fund']=min(stat['fund'],(p*(D(p,F)-Q0)-G(D(p,F))+G0).min());stat['n']+=1
    print('%(n)d economies with income effects (%(skip)d not solved, %(mis)d with demand that does not fall everywhere): best price of a seller differs from the competitive one by at most %(br).1e, and from marginal cost at other prices of rivals by %(eff).1e;'%stat)
    print('  most that a departure leaves after the charge %(pay).1e; least yearly balance of the fund in a market %(fund).1e; least change of utility of a person %(low).1e'%stat)
def auction():
    # demand 5-p, old quantity 2; costs of bidders around 1
    for m in (2,3,5,10,30):
        c=np.sort(rng.uniform(1,1.4,(200000,m)),1);r=lambda c:(4*0+ (3-c)**2/2);print('  right to serve new sales, %d bidders: net expense of the fund as share of the gain %.4f'%(m,((r(c[:,0])-r(c[:,1]))/r(c[:,0])).mean()))
run();auction()
