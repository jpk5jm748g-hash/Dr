import numpy as np
rng=np.random.default_rng(5);bad=0;w=0
for _ in range(500):
    c=rng.uniform(.3,2);al,el,b,ch=rng.uniform(.2,2),rng.uniform(1.1,4),rng.uniform(0,2),c+rng.uniform(1,4)
    D=lambda p:al*p**-el+b*np.maximum(ch-p,0)
    r=c*rng.uniform(1.1,4);p0=r;X=[r]
    for k in range(12):
        g=np.linspace(.2*c,3*r,60001);f=(g-c)*D(g)-(g-r)*D(r);p=g[f.argmax()];step=g[1]-g[0]
        bad+=not(c-step<=p<=r+step);r=p;X.append(p)
    w=max(w,(X[-1]-c)/(X[0]-c))
print('outside (cost, record):',bad,'; largest share of the first markup left after 12 sellers %.1e'%w)
from scipy.optimize import brentq
S=(.2226,.1464,.2166)
def g(k,b,o=1.013):
    x=1.
    for s in S:x*=1+2.85*k*s
    return x**(1/(3*(1-b)))*o**(1/(1-b))-1
print('table',[round(100*g(k,b),1) for b in(.33,.4,.5) for k in(.10,.13,.17)])
for t in(.04,.06,.08,.10,.12):print(t,['%.4f'%brentq(lambda k:g(k,b)-t,0,1) for b in(.33,.4,.5)])
print('kappa 0.13 gives',[round(100*g(.13,b),1) for b in(.33,.4,.5)])
