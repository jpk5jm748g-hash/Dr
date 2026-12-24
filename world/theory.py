"""Random tests of the theorems of 'One Ledger for the World'."""
import numpy as np,itertools
rng=np.random.default_rng(69);say=lambda *a:print(*a,flush=True)
b=0
for _ in range(20000): # peace range, wager
    V=1;w=rng.uniform(0,.9,2);y=(w[0]+(V-w.sum())/2);b+=((w.sum()<V)!=(y>w[0] and V-y>w[1]))
    q1,q2,K=rng.uniform(0,1,3);W=w*rng.uniform(1,1.5);om=q1+q2-1;tot=V+om*K
    y=W[0]-q1*K+(tot-W.sum())/2;g1=y+q1*K-W[0];g2=V-y-K+q2*K-W[1];b+=(W.sum()<tot-1e-12)!=(g1>0 and g2>0)
say('peace and wager: 20000 cases, %d violations'%b)
b=c=0
for _ in range(3000): # price of peace: payments of the theorem and cheapest payments by linear programming in closed form
    T=40;d=rng.uniform(.7,.98);g=np.r_[np.cumsum(rng.normal(0,1,T))+rng.normal(0,2),np.zeros(1)];g=np.maximum(g,0)
    E=np.zeros(T+2)
    for t in range(T,-1,-1):E[t]=max(g[t],d*E[t+1])
    e=E[:T+1]-d*E[1:];b+=(e<-1e-9).any()
    pv=np.array([sum(d**(s-t)*e[s] for s in range(t,T+1)) for t in range(T+1)]);b+=(pv<g-1e-7).any() or abs(pv[0]-max(d**t*g[t] for t in range(T+1)))>1e-7
    for _ in range(5): # other nonnegative payments that are cheaper must fail somewhere
        a=rng.gamma(.5,1,T+1);a*=.999*E[0]/max(sum(d**s*a[s] for s in range(T+1)),1e-12)
        if E[0]>1e-6:
            pa=np.array([sum(d**(s-t)*a[s] for s in range(t,T+1)) for t in range(T+1)]);c+=not (pa<g-1e-12).any()
say('price of peace: 3000 paths, %d violations, %d cheaper payments that would also do'%(b,c))
d=.95;P=np.full(200,50.);A=np.minimum(45+2*np.arange(200),65.);g=np.maximum(A-P,0);say('  example: strength 45 growing by 2 a year to 65, peace worth 50, delta .95: price %.2f, paid from year %d'%(max(d**t*g[t] for t in range(200)),int(np.argmax([d**t*g[t] for t in range(200)]))))
b=0
for _ in range(20000): # offers
    d=rng.uniform(.5,.98);H=rng.uniform(.5,2);n=30;t=H*rng.uniform(.3,1.6,n);best=max([H]+[H*(1-d**k)+d**k*t[k] for k in range(1,n)]);dp=H
    for k in range(n-1,-1,-1):
        cont=(1-d)*H+d*dp;acc=t[k]>=cont-1e-12;dp=max(t[k],cont)
        if k==0:b+=acc!=(t[0]>=best-1e-9)
say('offers: 20000 schedules, %d violations'%b)
eps=.02;n=np.random.default_rng(1).geometric(eps,200000).mean();say('false alarms: mean length of a peace that ends at the first alarm %.1f rounds, formula %.1f'%(n,1/eps))
b=0
for _ in range(20000): # object that cannot be divided
    n=int(rng.integers(2,6));v=rng.uniform(0,1,n);s=rng.dirichlet(np.ones(n));w=rng.uniform(0,1.5,n);w[0]=v[0];k=w.argmax()
    got=v[0]-(1-s[0])*v[0] if k==0 else s[0]*w[k];b+=got<s[0]*v[0]-1e-12
say('one object: 20000 cases, %d violations'%b)
b=0
def play(r,L): # pledges in turn on a grid, backward induction; ties go to peace
    m=len(L)
    from functools import lru_cache
    @lru_cache(None)
    def f(j,r):
        if j==m:return (r<=0,())
        best=None
        for x in range(0,max(r,0)+1):
            ok,p=f(j+1,r-x);u=(L[j] -x) if ok else 0
            if best is None or u>best[0] or (u==best[0] and ok and not best[1]):best=(u,ok,(x,)+p)
        return best[1:]
    return f(0,r)
for _ in range(1500):
    m=int(rng.integers(1,5));L=tuple(int(x) for x in rng.integers(1,9,m));r=int(rng.integers(1,30));ok,p=play(r,L);b+=ok!=(sum(L)>=r) or (ok and (sum(p)!=r or any(x>l for x,l in zip(p,L))))
    if sum(L)>r: # proportional pledges with refund: no gain by any other pledge
        x=[r*l/sum(L) for l in L]
        for j in range(m):b+=L[j]-x[j]<0
say('who pays: 1500 games in turn, %d violations'%b)
b=0
for _ in range(3000): # joining: superadditive games, random order
    n=5;V={}
    base=rng.uniform(0,1,n)
    for k in range(n+1):
        for S in itertools.combinations(range(n),k):
            if k==0:V[S]=0;continue
            if k==1:V[S]=base[S[0]];continue
            V[S]=max(V[tuple(sorted(set(S)-set(T)))]+V[T] for j in range(1,k) for T in itertools.combinations(S,j))+rng.uniform(0,.3)
    o=list(rng.permutation(n));S=[o[0]];share={o[0]:V[(o[0],)]}
    for i in o[1:]:
        new=V[tuple(sorted(S+[i]))];old=sum(share.values());b+=new<old+V[(i,)]-1e-9;ex=(new-old-V[(i,)])/(len(S)+1);share={j:x+ex for j,x in share.items()};share[i]=V[(i,)]+ex;S.append(i)
    b+=any(share[i]<V[(i,)]-1e-9 for i in range(n))
    for i in range(n):b+=V[tuple(j for j in range(n) if j!=i)]<sum(base)-base[i]-1e-9
say('joining: 3000 worlds, %d violations'%b)
b=0
for _ in range(1000): # opening of trade with old baskets kept: exchange economies, Cobb-Douglas, linear technologies
    n,m=int(rng.integers(2,6)),3;a=rng.dirichlet(np.ones(m),n);prod=rng.uniform(.2,2,(n,m));L=rng.uniform(.5,2,n)
    x0=a*L[:,None]*prod;Y0=x0.sum(0)  # autarky: labour shares a
    p=np.ones(m)
    for _ in range(3000): # world equilibrium with incomes p.x0 + equal part of the surplus (smoothed supply)
        v=p*prod;s=np.exp(200*(v/v.max(1)[:,None]-1));s/=s.sum(1)[:,None];Y=(L[:,None]*prod*s).sum(0)
        inc=x0@p;sur=(p@Y-inc.sum())/n;x=a*(inc+max(sur,0))[:,None]/p;z=x.sum(0)-Y;p=p*np.exp(.05*z/(Y+x.sum(0)+1e-9));p/=p.sum()
    v=p*prod;Ymax=(L*v.max(1)).sum();b+=Ymax<p@Y0-1e-9
say('opening of trade: 1000 worlds, value of new output below that of the old one: %d'%b)
b=0
for _ in range(20000):
    M,B=rng.uniform(.1,2,2);m=int(rng.integers(1,20));s=np.linspace(0,1,1001);gain=(s*M-(1-(1-s)**m)*B).max();b+=(gain<1e-9)!=(M<=B+1e-9) and abs(M-B)>1e-3
say('money handed on: 20000 cases, %d violations'%b)
b=0
for _ in range(20000): # migration
    K,L,M=rng.uniform(.5,5,3);al=rng.uniform(.1,.9);F=lambda l:K**al*l**(1-al);w=(1-al)*K**al*(L+M)**(-al);b+=F(L+M)-M*w<F(L)-1e-12
    base,home,mv,l=rng.uniform(0,1,4);b+=((base-home-mv>l)!=(base-mv-l>home))
    n=5;B1,c1=rng.uniform(0,1,(2,n));b+=(B1.sum()>=c1.sum())!=(np.maximum(B1-c1,0).sum()>=np.maximum(c1-B1,0).sum())
    phi,t,mm=rng.uniform(0,1),rng.uniform(0,.15),.15;b+=(mm*phi>=t)!=(phi>=t/mm)
    k=int(rng.integers(1,9));p=1/(k+1);g=np.linspace(0,1,1001);b+=(g*np.maximum(1-(k-1)*p-g,0)).max()>p*(1-k*p)+1e-9 or k*p*(1-k*p)>.25+1e-12
say('migration, last mile, tax floor, chains: 20000 cases each, %d violations'%b)
b=0
for _ in range(20000): # power over supplies: demand up to what the target loses; standby sources; shared or own
    v,alt=rng.uniform(0,2,2);b+=abs(max(0,v-alt)-(v-min(v,alt)))>1e-12
    n=int(rng.integers(2,12));F,vv=rng.uniform(0,1,2);b+=(F/n<vv) and not (F<n*vv)
    W=np.sort(rng.uniform(0,1,n))[::-1] # location contest: ascending offers
    p=np.zeros(n);step=.002;cur=0;lead=0;ch=True
    while ch:
        ch=False
        for i in range(n):
            if i!=lead and W[i]>cur+step:cur+=step;lead=i;ch=True
    b+=abs(cur-W[1])>2.1*step*1.5 or (lead!=0 and W[0]-W[lead]>3*step)
    if _>1500:break
say('power and location contests: 1500 cases, %d violations'%b)
b=0
for _ in range(20000): # number of sources
    q=rng.uniform(.01,.6);L=rng.uniform(1,50);c=rng.uniform(.01,1);l=L*rng.uniform(0,1);m=np.arange(1,60);opt=lambda z,s=0:m[np.argmin(c*m+z*q**m-s)]
    a,pr=opt(L),opt(l);b+=pr>a;k=1
    while q**k*(1-q)*L>c:k+=1
    b+=k!=a
say('sources: 20000 cases, %d violations'%b)
b=0
for _ in range(5000): # interest rates: one goal per country
    n=int(rng.integers(2,8));a=rng.uniform(.5,2);bb=rng.uniform(0,.99*a/(n-1));s=rng.normal(0,1,n);r=np.zeros(n)
    for _k in range(6000):r=(s-bb*(r.sum()-r))/a
    b+=np.abs(s-a*r-bb*(r.sum()-r)).max()>1e-6
say('interest rates: 5000 worlds, %d in which acting alone misses the goals'%b)
b=0
for _ in range(20000): # a government: bound on what it keeps, guarantee, weights
    n=int(rng.integers(3,12));a=rng.gamma(1,1,n);b+=(a.max()<a.sum()/2)!=all(a.sum()-x>x for x in a)
    s,u=rng.uniform(0,1,(2,6));b+=abs(np.minimum(s,u).sum()+np.maximum(0,s-u).sum()-s.sum())>1e-9
from math import lgamma,log,exp,pi,sqrt
for N in(101,10001,10**8+1):say('  chance to decide among %d: exact %.4e, formula %.4e'%(N,exp(lgamma(N)-2*lgamma((N-1)/2+1)-(N-1)*log(2)),sqrt(2/(pi*N))))
say('government: 20000 cases, %d violations'%b)
