"""How far errors in the Bank of Korea table for 2024 (33 sectors) move the demand needed for +12 percent value added.
All coefficients wrong by up to eps in any direction: exact range by rounds; independent errors: 20000 random tables."""
import numpy as np
A=np.loadtxt('Ad_2024.csv',delimiter=',');f,v=np.loadtxt('fd_va_2024.csv',delimiter=',',skiprows=1).T
neg=A.min();A=np.maximum(A,0);n=33;I=np.eye(n);f0=f.sum()
val=lambda t:(1+t)*(v*1)@np.linalg.solve(I-(1+t)*A,f)
x=np.linalg.solve(I-A,f);mu=np.linalg.solve(I-A.T,v);V=mu@f;R=1+(mu@A@x)/V
VA=304.66316172;need=VA/(V/f0)
W=np.r_[(mu[:,None]*A*x).ravel(),v*x];w=W.max()/W.sum()
print('spectral radius %.4f  sum of final demand %.1f  value added %.1f  negative entries down to %.5f set to 0'%(max(abs(np.linalg.eigvals(A))),f0,V,neg))
print('mean number of rounds R = %.4f   check of the weights %.2e   largest share w = %.4f  sqrt %.4f'%(R,abs(W.sum()/(V*R)-1),w,w**.5))
print('needed demand for +12 percent: %.1f'%need)
rng=np.random.default_rng(1)
for e in(.01,.05,.1):
    lo,hi=val(-e),val(e);J=V*(1-e)**R
    assert J<=lo<=V<=hi
    s=[]
    for _ in range(20000):
        E=1+e*rng.uniform(-1,1,(n,n));s.append((v*(1+e*rng.uniform(-1,1,n)))@np.linalg.solve(I-A*E,f))
    s=np.array(s);sd=e/3**.5
    assert lo<=s.min() and s.max()<=hi
    first=sd*(W**2).sum()**.5/V
    print('eps %.2f: value added %.4f to %.4f of the central value (bound by rounds %.4f); demand %.1f to %.1f; never below %.1f'%(e,lo/V,hi/V,J/V,need*V/hi,need*V/lo,VA))
    print('   independent errors: relative sd %.5f, first order %.5f, bound R*sqrt(w) %.5f; demand 99 percent range %.1f to %.1f'%(s.std()/V,first,sd*R*w**.5,need*V/np.quantile(s,.995),need*V/np.quantile(s,.005)))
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
