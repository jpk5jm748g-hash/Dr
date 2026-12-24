"""Random tests of the last eight theorems."""
import numpy as np
from itertools import permutations
rng=np.random.default_rng(8)
b=0
for _ in range(3000): # defence, p=exp(-k x)
    n=rng.integers(2,8);k=rng.uniform(.5,3,n);g=rng.uniform(1,9,n);c=rng.uniform(.1,2,n)
    X=lambda m:np.maximum(0,np.log(g/(c+m))/k)
    full=X(0).sum();B=full*rng.uniform(.1,.95);lo,hi=0,20
    for _ in range(80):
        m=(lo+hi)/2;lo,hi=(m,hi) if X(m).sum()>B else (lo,m)
    for _ in range(40):
        y=rng.dirichlet(np.ones(n))*B;b+=(g*np.exp(-k*y)-c).max()<hi-1e-9
        y=X(hi)+rng.normal(0,.02,n);y=np.maximum(y,0);y*=min(1,B/y.sum()) if y.sum()>0 else 1;b+=(g*np.exp(-k*y)-c).max()<hi-1e-7
print('defence: 3000 cases, %d better defences found'%b)
b=0
for _ in range(20000): # tariffs: value of the best plan by dynamic programming over the state (rounds of war left)
    f,w=1.,rng.uniform(0,.95);G=rng.uniform(0,2);d=rng.uniform(.2,.95);T=int(rng.integers(1,12));V=np.zeros(T+1)
    for _ in range(600):V=np.r_[max(f+d*V[0],f+G+d*V[T]),w+d*V[:-1]]
    best=V[0]-1/(1-d);cond=G<=(f-w)*sum(d**j for j in range(1,T+1));gap=abs(G-(f-w)*sum(d**j for j in range(1,T+1)))
    if gap>1e-3:b+=(best<1e-7)!=cond
print('tariffs: 20000 games, %d violations'%b)
b=0
for _ in range(3000): # votes on a grid, points
    v=rng.normal(0,1,7);q=.01;N=np.linspace(-.03,.03,60001);n=np.array([N[np.argmax(q*x*N-N**2)] for x in v]);b+=abs(v.sum())>1e-2 and (n.sum()>0)!=(v.sum()>0)
    a=rng.normal(0,1,4);z=rng.normal(size=(500,4));z/=np.linalg.norm(z,axis=1)[:,None];b+=(z@a).max()>a@a/np.linalg.norm(a)+1e-9
print('ballots: 3000 votes, %d violations'%b)
b=0
for _ in range(20000): # lenders
    n=int(rng.integers(2,9));A=1;D=rng.uniform(1.001,4);l=rng.uniform(.02,.99);alld=l*A/n;wait=max(0,l*A-D*(n-1)/n);b+=wait>alld+1e-12
    b+=(l>1/n+1e-9) and not min(D/n,l*A)>A/n
    e=rng.uniform(.1,5);s=np.linspace(0,1,2001);b+=abs(s[np.argmax(s*(1-s)**e)]-1/(1+e))>1e-3
print('debts: 20000 cases, %d violations'%b)
a,r,B,m=rng.gamma(2,1,(4,10**6));best=np.maximum(np.maximum(a,r),B-m);w=3.
home=np.where(a>=w,a,0);out=np.maximum(np.maximum(np.where(a>=w,a,-1),r),B-m);loss=best-out;pred=np.where((np.maximum(r,B-m)<a)&(a<w),a-np.maximum(r,B-m),0)
z=1.;h=np.maximum(a,r);mv=B-m>h+z;out=np.where(mv,B-m,h);p2=np.where((B-m-h>0)&(B-m-h<z),B-m-h,0)
print('union: 1000000 people, largest error %.1e and %.1e'%(abs(loss-pred).max(),abs(best-out-p2).max()))
b=0
for _ in range(20000): # heirs
    n=int(rng.integers(2,7));v=rng.uniform(0,1,n);o=rng.uniform(0,1.5,n);o[0]=v[0];k=o.argmax();got=v[0]-(n-1)*v[0]/n if k==0 else o[k]/n;b+=got<v[0]/n-1e-12
    B1=v.max();b+=any(x-(n-1)*B1/n>B1/n+1e-12 for x in v)
r_=.03;T=-np.log(1-.5*r_/.05)/np.log(1+r_);print('heirs: 20000 cases, %d violations; years for tax 1/2, profit 5%%, interest 3%%: %.2f'%(b,T))
b=0
for _ in range(2000): # races with learning B(e)=2k sqrt(e): e*=k^2
    n=int(rng.integers(2,9));W=rng.uniform(.5,20);k=rng.uniform(.1,1);es=k*k;t=W*(n-1)/(n*n*es);g=np.linspace(1e-6,1,40001)*6*max(es,W)
    u=lambda e,E,t:W*e/(e+E)+2*k*np.sqrt(e)-(1+t)*e
    b+=u(g,(n-1)*es,t).max()>u(es,(n-1)*es,t)+1e-9
    lo,hi=1e-9,1e4
    for _ in range(200):
        e=(lo+hi)/2;lo,hi=(e,hi) if W*(n-1)/(n*n*e)+k/np.sqrt(e)>1 else (lo,e)
    b+=e<=es or 2*k*np.sqrt(e)-e>=2*k*np.sqrt(es)-es or u(g,(n-1)*e,0).max()>u(e,(n-1)*e,0)+1e-8
    e0=W*(n-1)/n**2;b+=(W*g/(g+(n-1)*e0)-g).max()>W/n-e0+1e-9
print('races: 2000 contests, %d violations'%b)
c=0
for _ in range(100000):
    s=np.sort(rng.exponential(1,5));F=rng.uniform(.5,1)*s.sum();L=list(s)
    while L and L[0]<F/len(L):L.pop(0)
    c+=not L
print('villages: 100000 villages worth keeping, share emptied by equal fees %.3f'%(c/1e5))
