"""How far errors in the Bank of Korea table for 2024 (33 and 380 sectors) move the demand needed for +12 percent value added.
All coefficients wrong by up to eps in any direction: exact range by rounds; independent errors: random tables."""
import numpy as np
def study(name,A,f,v,draws):
    print('==',name)
    neg=A.min();A=np.maximum(A,0);n=len(f);I=np.eye(n);f0=f.sum()
    val=lambda t:(1+t)*(v*1)@np.linalg.solve(I-(1+t)*A,f)
    x=np.linalg.solve(I-A,f);mu=np.linalg.solve(I-A.T,v);V=mu@f;R=1+(mu@A@x)/V
    VA=.12*GDP;need=VA/(V/f0)
    W=np.r_[(mu[:,None]*A*x).ravel(),v*x];w=W.max()/W.sum()
    print('spectral radius %.4f  sum of final demand %.1f  value added %.1f  negative entries down to %.5f set to 0'%(max(abs(np.linalg.eigvals(A))),f0,V,neg))
    print('mean number of rounds R = %.4f   check of the weights %.2e   largest share w = %.4f  sqrt %.4f'%(R,abs(W.sum()/(V*R)-1),w,w**.5))
    print('needed demand for +12 percent: %.1f'%need)
    rng=np.random.default_rng(1)
    for e in(.01,.05,.1):
        lo,hi=val(-e),val(e);J=V*(1-e)**R
        assert J<=lo<=V<=hi
        s=[]
        for _ in range(draws):
            E=1+e*rng.uniform(-1,1,(n,n));s.append((v*(1+e*rng.uniform(-1,1,n)))@np.linalg.solve(I-A*E,f))
        s=np.array(s);sd=e/3**.5
        assert lo<=s.min() and s.max()<=hi
        first=sd*(W**2).sum()**.5/V
        print('eps %.2f: value added %.4f to %.4f of the central value (bound by rounds %.4f); demand %.1f to %.1f; never below %.1f'%(e,lo/V,hi/V,J/V,need*V/hi,need*V/lo,VA))
        print('   independent errors: relative sd %.5f, first order %.5f, bound R*sqrt(w) %.5f; demand 99 percent range %.1f to %.1f'%(s.std()/V,first,sd*R*w**.5,need*V/np.quantile(s,.995),need*V/np.quantile(s,.005)))
A33=np.loadtxt('Ad_2024.csv',delimiter=',');f33,v33=np.loadtxt('fd_va_2024.csv',delimiter=',',skiprows=1).T;z=np.load('io2024_380.npz')
GDP=float(v33@np.linalg.solve(np.eye(33)-A33,f33)) # value added created by all domestic final demand
study('33 sectors',A33,f33,v33,20000);study('380 sectors',z['A'],z['f'],z['v'],1500)
kap=lambda k:np.prod([1+2.85*k*s for s in(.2226,.1464,.2166)])**(2/3)
print('long-run growth by (64.1): kappa .10 %.4f  .105 %.4f  .13 %.4f  .17 %.4f ; .10 with own growth of 0.6 percent %.4f'%(kap(.1)-1,kap(.105)-1,kap(.13)-1,kap(.17)-1,kap(.1)*1.006-1))
# votes: claims of the theorem against every group, random cases, exact fractions; and groups that win when the condition fails
from fractions import Fraction as F
from itertools import combinations
import random
random.seed(2);c=[0,0];bad=0
for _ in range(20000):
    n_=random.randint(2,7);g=random.randint(1,n_);b=[F(random.randint(0,12)) for _ in range(n_)];Vp=sum(b);t=F(random.randint(0,6),6);V_=Vp+F(random.randint(0,30),3)
    ok=V_-Vp>=t*F(n_-g,g)*Vp;Z=V_-(1-t)*Vp
    k=[(1-t)*x+Z/n_ for x in b] if ok else None
    if not ok: # any claims: here random ones
        r=[random.randint(0,9)+F(1,9) for _ in b];k=[V_*x/sum(r) for x in r]
    win=any((1-t)*sum(b[i] for i in S)+t*Vp>sum(k[i] for i in S) for S in combinations(range(n_),g))
    c[ok]+=1;bad+=win==ok
print('votes: %d cases where the condition holds, %d where it fails, %d violations'%(c[1],c[0],bad))
# growth by policy alone (several stocks, elasticities summing to one): the rate solving the equation against simulated rates; bounded output if the sum is below one
bad=0;worst=0;rng=np.random.default_rng(1)
for _ in range(2000):
    k=rng.integers(1,6);b=rng.uniform(.2,.6);eta=rng.dirichlet(np.ones(k));B=rng.uniform(.3,3);de=rng.uniform(.03,.3);d=rng.uniform(.03,.3,k);sg=rng.uniform(.1,.4);r=rng.uniform(.002,.1,k)
    lhs=lambda g:b*np.log(sg/(g+de))+(1-b)*(np.log(B)+(eta*np.log(r/(g+d))).sum())
    lo=-min(de,d.min())+1e-13;hi=1e4
    for _ in range(200):
        m=(lo+hi)/2
        if lhs(m)>0:lo=m
        else:hi=m
    g=lo;s=np.r_[rng.uniform(.1,10),rng.uniform(.1,10,k)]
    lam=0
    for t in range(4000):
        y=s[0]**b*(B*np.prod(s[1:]**eta))**(1-b);n_=np.r_[(1-de)*s[0]+sg*y,(1-d)*s[1:]+r*y];z=n_.sum();q=z/s.sum();s=n_/z
    worst=max(worst,abs(q-1-g));bad+=(q-1>=.12)!=(lhs(.12)>=0)
print('policy alone: 2000 random economies, largest distance between predicted and simulated growth %.2e, wrong answers to "at least 12 percent" %d'%(worst,bad))
top=0
for _ in range(500):
    k=rng.integers(1,6);b=rng.uniform(.2,.6);eta=rng.dirichlet(np.ones(k))*rng.uniform(.1,.9);B=rng.uniform(.3,3);de=rng.uniform(.03,.3);d=rng.uniform(.03,.3,k);sg=rng.uniform(.1,.4);r=rng.uniform(.002,.1,k)
    s=np.r_[1.,np.ones(k)]
    for t in range(6000):
        y=s[0]**b*(B*np.prod(s[1:]**eta))**(1-b);n_=np.r_[(1-de)*s[0]+sg*y,(1-d)*s[1:]+r*y];q=n_.sum()/s.sum();s=n_
    top=max(top,q-1)
print('sum below one: largest growth left after 6000 years in 500 economies %.2e'%top)
# inputs: Bank of Korea, 2024 extension table, 380 sectors and their sum to 33
