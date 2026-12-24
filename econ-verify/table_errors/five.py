"""Random tests: insurers, tax reform, holdouts, dismissal payments, data values."""
import numpy as np,random
rng=np.random.default_rng(3);random.seed(3)
bad=0
for _ in range(3000): # insurers: best selection against the bound
    n=200;x=rng.integers(0,6,n);c=rng.gamma(2,1,n)*(1+x);r=np.array([c[x==k].mean() if (x==k).any() else 0 for k in range(6)])[x];z=r-c;s=rng.uniform(0,.9)
    bad+=(1-s)*np.maximum(z,0).sum()/n>.5*(1-s)*z.std()+1e-9
print('insurers: 3000 populations, %d violations'%bad)
bad=b3=0
for _ in range(20000): # taxes: Cobb-Douglas with leisure; goods 0..2, good 3 = leisure; tax on work t3<0 means leisure is cheap
    m=int(rng.integers(2,6));p=rng.uniform(.5,2,4);t0=rng.uniform(0,.8,4)*p;t0[3]*=-1;prop=rng.random()<.5;t1=t0*rng.uniform(0,1) if prop else np.r_[rng.uniform(0,.8,3)*p[:3],-rng.uniform(0,.8)*p[3]]
    a=rng.dirichlet(np.ones(4),m);E=rng.uniform(.5,3,m) # hours endowment; x=(goods, leisure-E)
    q0,q1=p+t0,p+t1;d0=a*(q0[3]*E)[:,None]/q0;x0=d0.copy();x0[:,3]-=E
    pay=x0@(t1-t0);inc=q1[3]*E+pay;d1=a*inc[:,None]/q1;x1=d1.copy();x1[:,3]-=E
    u=lambda d:(a*np.log(d)).sum(1);D=(x1-x0).sum(0);tr=x1.sum(0)@t1-x0.sum(0)@t0-pay.sum()
    bad+=(u(d1)<u(d0)-1e-9).any() or abs(tr-t1@D)>1e-8 or (t1-t0)@D>1e-8;b3+=prop and tr<-1e-9
print('tax reforms: 20000 economies, %d violations; proportional cuts with a loss of the treasury %d'%(bad,b3))
bad=0
for n in range(1,31): # holdouts: recursion
    D=1.;got=[]
    for j in range(n):got.append(D/2);D/=2
    bad+=abs(D-2.**-n)>1e-15 or abs(sum(got)+D-1)>1e-12
print('holdouts: n up to 30, %d violations; with 10 owners the builder keeps %.6f'%(bad,2.**-10))
J=rng.normal(0,1,10**6);H=rng.gamma(2,.5,10**6);end=(J-H)<-H;print('dismissals: 1000000 jobs, wrong ends %d'%((end!=(J<0)).sum()))
T=1.0;V=J-H;wrong=((V<0)&(V-0.0>-T)&(J>0)).sum();print('   free end instead: jobs worth keeping that are ended %.3f of all'%(((V<0)&(J>0)).mean()))
bad=0
for _ in range(3000): # data: random coverage functions (adding less and less), and their mirror image
    n=random.randint(2,8);U=24;w=[random.random() for _ in range(U)];S=[{u for u in range(U) if random.random()<.3} for _ in range(n)]
    v=lambda A:sum(w[u] for u in set().union(*[S[i] for i in A])) if A else 0.
    N=list(range(n));V=v(N);M=sum(V-v([j for j in N if j!=i]) for i in N);bad+=M>V+1e-9
    g=lambda A:V-v([j for j in N if j not in A]);M2=sum(g(N)-g([j for j in N if j!=i]) for i in N);bad+=M2<g(N)-1e-9
for a in(.1,.3,.7):
    for n in(10,1000,10**6):
        s=n*(1-(1-1/n)**a);bad+=s<a-1e-9
        k=max(1,n//10);bad+=1-(1-k/n)**a<k*(1-(1-1/n)**a)-1e-9
print('data: 3000 value functions, %d violations; share for a=0.1, n=1000: %.5f'%(bad,1000*(1-(1-1/1000)**.1)))
