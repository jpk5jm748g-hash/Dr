"""Hostile tests for Chapter 67. Each block looks for a failure of a claim or tests its repaired form."""
import numpy as np
from scipy.optimize import brentq
rng=np.random.default_rng(101)
def sellers():
    a=4.;x0=2.                                             # demand 5-p, cost 1: monopoly markup a/2=2
    for d in (0.,.2,1/3,.5,.8,.96):
        T=400;w=d**np.arange(T)                            # maximize sum d^t (x y+a y-x^2-y^2), y last year's markup, solved exactly
        M=np.zeros((T,T));b=np.zeros(T)
        for t in range(T):
            M[t,t]=2*(1+(d if t<T-1 else 0));b[t]=d*a if t<T-1 else 0
            if t:M[t,t-1]=-1
            else:b[t]+=x0
            if t<T-1:M[t,t+1]=-d
        x=np.linalg.solve(M,b);print('sellers: discount %.2f'%d,'renewed records, markup in years 1-5',np.round(x[:5],3),'year 100 %.4f'%x[99],'formula %.4f'%(d*a/(1+d)),'; fixed records 1.0 in every year')
def multiple():
    """after a reform that adds goods, payments from records, income effects: how many equilibria?"""
    best=None;cnt=0
    for trial in range(60000):
        s1,s2=rng.uniform(.05,.4,2);w1,w2=rng.uniform(.02,.98,2);I1,I2=1.,rng.uniform(.3,3);e=np.exp(rng.uniform(-3,3,2))
        def dem(p,I,w,s):P=w*p**(1-s)+(1-w);return I*w*p**(-s)/P,I*(1-w)/P
        c1=dem(1.,I1,w1,s1);c2=dem(1.,I2,w2,s2);E1=(c1[0]+e[0],c1[1]);E2=(c2[0],c2[1]+e[1])       # the new output of each good belongs to one person
        g=np.exp(np.linspace(-9,9,400));z=dem(g,g*E1[0]+E1[1],w1,s1)[0]+dem(g,g*E2[0]+E2[1],w2,s2)[0]-E1[0]-E2[0]
        k=int((z[1:]*z[:-1]<0).sum())
        if k>1:
            cnt+=1;m=max(e[0]/(c1[0]+c2[0]),e[1]/(c1[1]+c2[1]))
            if best is None or m<best[0]:best=(m,k,s1,s2,w1,w2,I2,e)
    print('uniqueness after a reform with income effects: %d of 60000 economies have several equilibria;'%cnt,'smallest reform among them adds %.0f%% to one good'%(100*best[0]) if best else '',best)
def three():
    s,w,e=.2,.8,2.
    def d(p,I,w):P=w*p**(1-s)+(1-w);return I*w*p**-s/P,I*(1-w)/P
    I1=lambda p:p*(w+e)+1-w;I2=lambda p:p*(1-w)+w+e;z=lambda p:d(p,I1(p),w)[0]+d(p,I2(p),1-w)[0]-1-e
    g=np.exp(np.linspace(-9,9,4000));v=z(g);u=lambda c,w:(w**(1/s)*c[0]**(1-1/s)+(1-w)**(1/s)*c[1]**(1-1/s))**(1/(1-1/s))
    for i in range(3999):
        if v[i]*v[i+1]<0:
            p=brentq(z,g[i],g[i+1]);print('three equilibria after a large reform: price %.4f, gains of the two persons in percent'%p,np.round([100*(u(d(p,I1(p),w),w)/u((w,1-w),w)-1),100*(u(d(p,I2(p),1-w),1-w)/u((1-w,w),1-w)-1)],2))
def firms():
    """no profit tax: price-taking firms repay their own old customers and keep the rest"""
    lose=0;w=1e9
    for _ in range(2000):
        K=int(rng.integers(1,4));F=int(rng.integers(1,5));n=int(rng.integers(2,7));p0=rng.uniform(.5,3,K);Q0f=rng.uniform(.1,3,(F,K));Q0=Q0f.sum(0)
        sh=rng.dirichlet(np.ones(n),K).T;q0=sh*Q0;b=rng.uniform(.2,3,(n,K));a=p0+b*q0
        h=rng.uniform(.1,2,(F,K));g=p0*rng.uniform(.3,1.5,(F,K));D=rng.uniform(0,2,F)      # new cost of firm f: C0_f - D_f + g(Q-Q0f)+h(Q-Q0f)^2/2
        # supply Q0f+(p-g)/h, demand (a-p)/b
        p=((a/b).sum(0)-Q0+(g/h).sum(0))/((1/b).sum(0)+(1/h).sum(0));dq=(p-g)/h;q=(a-p)/b
        prof=(p*(Q0f+dq)).sum(1)-(-D+(g*dq+h*dq**2/2).sum(1))-(p0*Q0f).sum(1)               # change of profit, old cost cancels
        net=prof-((p-p0)*Q0f).sum(1);w=min(w,(net-D).min())
        v=lambda q:(a*q-.5*b*q*q).sum(1);gain=v(q)-q@p+q0@(p-p0)-(v(q0)-q0@p0);lose+=int((gain<-1e-9).any())
    print('firms keep their profits: 2000 markets with up to 4 rival firms, customers with a loss',lose,'; gain of a firm minus the saving in its cost, smallest %.1e'%w)
def baseline():
    bad0=bad1=0;N=20000
    for _ in range(N):
        K=3;p0=rng.uniform(.5,3,K);q0=rng.uniform(.3,3,K);b=rng.uniform(.2,3,K);a=p0+b*q0;V=lambda p:((a-p)**2/(2*b)).sum()
        p1=p0-rng.uniform(-.3,.3,K)*b*q0*.9;pn=p0+rng.uniform(-.5,.9,K)*b*q0*.9
        bad0+=V(pn)+(pn-p0)@q0<V(p1)-1e-12;bad1+=V(pn)+(pn-p1)@q0+.5*((p1-p0)**2/b).sum()<V(p1)-1e-12
    print('moving baseline: worse off than without the reform, payment against yesterday %.3f of cases, repaired payment %d'%(bad0/N,bad1))
def learned():
    for m in (19,99,999):
        for nm,f in (('normal',lambda s:rng.normal(size=s)),('very heavy tails',lambda s:rng.standard_cauchy(s))):
            R=20000 if m>500 else 200000;z=f((R,m+1));print('worst case learned from',m,'audited cases,',nm,': new person loses in %.4f, bound %.4f'%((z[:,-1]<z[:,:-1].min(1)).mean(),1/(m+1)))
def identity():
    T=200;Y=np.exp(np.cumsum(rng.normal(.02,.05,T)));L=np.exp(np.cumsum(rng.normal(.01,.03,T)));K=np.exp(np.cumsum(rng.normal(.03,.04,T)));s=np.clip(.6+np.cumsum(rng.normal(0,.01,T)),.3,.9)
    w=s*Y/L;R=(1-s)*Y/K;d=lambda x:np.diff(np.log(x));sb=(s[1:]+s[:-1])/2
    tfp=d(Y)-sb*d(L)-(1-sb)*d(K);dual=sb*d(w)+(1-sb)*d(R)
    print('identity: output, labor, capital and shares drawn at random, no production function; residual minus growth of real factor incomes, largest %.1e'%abs(tfp-dual).max(),'(correlation %.6f)'%np.corrcoef(tfp,dual)[0,1])
if __name__=='__main__':sellers();multiple();three();firms();baseline();learned();identity()
