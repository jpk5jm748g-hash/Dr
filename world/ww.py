"""Tests: a peace all agree to; no world war by choice; no world war even without reason."""
import numpy as np
from itertools import combinations
r=np.random.default_rng(3);b=0
for _ in range(3000):
    n=int(r.integers(2,9));a=r.gamma(1,1,n);V=1;C=r.uniform(.5,1);x=V*a/a.sum();c=a.sum()*r.uniform(0,1.3);C2=r.uniform(0,1)
    for m in range(1,2**n-1):
        S=np.array([(m>>i)&1 for i in range(n)],bool);w=V-C if a[S].sum()>a[~S].sum() else 0;b+=w>x[S].sum()+1e-12
        win=a[S].sum()>a[~S].sum()+c;b+=win and c>=a.sum();b+=win and C2>.5*(1-c/a.sum()) and V-C2>=x[S].sum()
        b+=(C>=1-1/n) and V-C>S.sum()/n+1e-12
print('peace for all, common force: 3000 worlds, all alliances, %d violations'%b);b=0
for n in(3,5,7,9):
    s=(n+1)//2
    for C in np.linspace(0,1,201):
        ok=s/n>=1-C-1e-12;b+=ok!=(C>=.5*(1-1/n)-1e-12)
        if not ok: # no division: random search
            for _ in range(20):x=np.sort(r.dirichlet(np.ones(n)));b+=x[:s].sum()>=1-C
print('lowest damage for a stable division: %d violations'%b);b=0;worst=0
for _ in range(60):
    n=int(r.integers(3,12));k=int(r.integers(2,7));M=20000;p=r.dirichlet(np.ones(n));K=r.choice(n,(M,k),p=p)
    for m in range(1,2**(n-1)):
        S=np.array([(m>>i)&1 for i in range(n)],bool);I=S[K];q=min(I.all(1).mean(),(~I).all(1).mean());worst=max(worst,q-2.**-k)
print('split of the common force: largest excess over 2^-k %.4f; bound with 2^12 divisions at chance 1/1000: %.4f'%(worst,np.sqrt(np.log(2**12*1000)/(2*20000))))
print('example: %.4f below 0.1'%(.064+.936/32))
eta,th,bb,l=.01,.6,.3,12;t=np.arange(200);N=np.ceil((np.log(l/eta)+(t+1)*np.log(2))/(2*(th-bb)**2));print('mistaken orders, sum of bounds over 200 years %.5f below %.2f; commanders in year 0 and 199: %d, %d'%((l*np.exp(-2*N*(th-bb)**2)).sum(),eta,N[0],N[-1]))
