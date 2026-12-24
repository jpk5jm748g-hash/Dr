"""Chapter 67: growth with and without AI (Theorem 67.20), and lost work paid from records (Theorem 67.21)."""
import numpy as np
from scipy.optimize import brentq
rng=np.random.default_rng(8)
eps=.11;sig,dl,rho,d=.287,.073,.012,.15
print('share of work that AI must do, 1-eps/(1-beta):',[round(1-eps/(1-b),3) for b in(.33,.4,.5)])
def path(w,b=.4,gB=.01,T=400,s=None,om0=0.):
    """output normalized so that automation changes nothing in year 0; s: elasticity between automated and human work (None: one)"""
    K,S,Y=3.,rho/(.02+d),1.;K0,S0=K,S;L=[1.]
    for t in range(T):
        K,S=(1-dl)*K+sig*Y,(1-d)*S+rho*Y;k=K/K0
        N=k**w if s is None else (w*k**((s-1)/s)+1-w)**(s/(s-1)) if w<1 else k
        Y=k**b*(S/S0)**eps*((1+gB)**(t+1)*N)**(1-b);L.append(Y)
        if Y>1e60:break
    return np.array(L)
def first(L,x=.12):
    g=np.diff(np.log(L));i=np.where(g>=np.log(1+x))[0];return int(i[0]+1) if len(i) else None
for w in(0,.5,.7,.8,.817,.85,.9,1.):
    L=path(w);g=np.diff(np.log(L));print('AI share %.3f'%w,'growth in years 10, 50, 100, 200:',[('%.1f%%'%(100*np.expm1(g[i])) if i<len(g) else 'beyond') for i in(9,49,99,199)],'; first year with 12 percent:',first(L))
for w in(.9,.99,.999):
    L=path(w,s=.2);g=np.diff(np.log(L));print('human work essential (elasticity 0.2), AI share %.3f: growth in years 10,50,200,400'%w,['%.1f%%'%(100*np.expm1(g[i])) for i in(9,49,199,399)],'; largest %.1f%%'%(100*np.expm1(g.max())))
# knife edge a=1: growth converges to the solution of the formula
bad=0
for _ in range(300):
    b=rng.uniform(.3,.5);et=rng.uniform(.05,.5);w=1-et;ek=b+w*(1-b);es=et*(1-b);A=rng.uniform(.3,2);s_,r_,de,d_=rng.uniform(.1,.4),rng.uniform(.005,.1),rng.uniform(.03,.15),rng.uniform(.05,.3)
    f=lambda g:np.log(A)+ek*np.log(s_/(g+de))+es*np.log(r_/(g+d_));lo=-min(de,d_)+1e-12;g=brentq(f,lo,50)
    K,S=rng.uniform(.1,5,2)
    for _ in range(20000):
        Y=A*K**ek*S**es;K1,S1=(1-de)*K+s_*Y,(1-d_)*S+r_*Y;h=K1/K;K,S=K1/(K1+S1),S1/(K1+S1)
    bad+=abs(h-1-g)>1e-8
print('at the border growth converges to the formula, failures',bad,'of 300')
# lost work: goods made from hours, AI makes them for less; firms repay from records and keep profits
lose=0;w1=1e9;mn=1.
for _ in range(3000):
    n=int(rng.integers(2,8));w0=1.;p0=1.                                   # one hour makes one unit, old price = wage
    q=rng.uniform(.1,2,n);h=rng.dirichlet(np.ones(n))*q.sum();bq=rng.uniform(.2,3,n);bh=rng.uniform(.2,3,n)
    c=rng.uniform(.001,.9);cap=rng.uniform(0,3)*q.sum();hh=rng.uniform(.01,1)  # AI: cost c per unit plus rising part
    # price p = wage p (old technique still open): demand q+(1-p)/bq, hours h-(1-p)/bh>=0, AI supply (p-c)/hh
    D=lambda p:(q+(1-p)/bq).sum();H=lambda p:np.maximum(h-(1-p)/bh,0).sum();z=lambda p:D(p)-H(p)-max(p-c,0)/hh
    p=brentq(z,0,1);p=max(p,0);x=q+(1-p)/bq;l=np.maximum(h-(1-p)/bh,0);mn=min(mn,p)
    val=lambda x,l:((1+bq*q)*x-bq*x*x/2-(1-bh*h)*l-bh*l*l/2)
    T=(p-1)*q-(p-1)*h;gain=val(x,l)-p*x+p*l+T-(val(q,h)-q+h);noT=gain-T
    lose+=int((gain<-1e-9).any());w1=min(w1,noT.min())
print('lost work: lowest wage reached %.3f of the old one; worst loss without payments %.2f; markets with a loser after payments'%(mn,w1),lose,'of 3000')
