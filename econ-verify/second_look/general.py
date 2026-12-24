"""One push without public money; general equilibrium with income effects; many sellers with power."""
import numpy as np
from scipy.optimize import brentq,minimize
rng=np.random.default_rng(1224)
def selffin():
    n=0;w1=w2=9.;short=9.;share=[]
    q=np.linspace(0,1,4001)
    for _ in range(20000):
        a,b,e=rng.uniform(2,4),rng.uniform(.5,1.5),rng.uniform(.5,2.5);k0,k1=rng.uniform(0,1),rng.uniform(0,1.2);kind=rng.integers(3);top=2.5
        u={0:lambda x:a-b*x**e,1:lambda x:a*np.exp(-b*x),2:lambda x:a/(1+x)**e}[int(kind)];Q=q*top;U=np.r_[0,np.cumsum((u(Q)[1:]+u(Q)[:-1])/2*np.diff(Q))];G=k0*Q+k1*Q*Q/2;W=U-G;c=W.argmax()
        if c<50:continue
        i=int(rng.uniform(.1,.9)*c);phi=u(Q)*(Q-Q[i])-G+G[i];d=rng.uniform(.3,.97)
        T=int(rng.integers(1,40));S=rng.integers(0,4001,T) if rng.random()<.3 else np.minimum(i+np.cumsum(rng.integers(0,max(2,2*(c-i)//T+2),T)),4000);wt=d**np.arange(T)*(1-d);wt[-1]/=(1-d)
        A=(wt*phi[S]).sum()             # (1-delta)V
        if A<0:continue
        ok=np.where(phi[:c+1]>=A)[0];ok=ok[ok>=i];n+=1
        short=min(short,phi[i:c+1].max()-A if len(ok) else -1);j=ok[-1];
        if (np.diff(phi,2)<1e-9).all():w1=min(w1,W[j]-(wt*W[S]).sum())
        share.append((W[c]-W[j])/(W[c]-W[i]))
    print('push without public money: %d sellers and paths; a target that pays for itself always exists (margin %.1e); with concave profit no path with the same value has a larger total gain (least difference %.1e)'%(n,short,w1))
    for nm,m in (('yearly',1),('monthly',12),('weekly',52)):
        s=(1-.96**(1/m))**.5;g=s/(1+s);y=(1-(1-2*g)**.5)/2;print('  linear demand, decisions %s: share of the gain the seller must keep %.4f, levy as share of the old gap %.4f, share of the gain lost %.5f'%(nm,g,y,y*y))
def ces(p,I,a,s):
    pw=p**(1-s[:,None]);x=a*p**(-s[:,None]);return x*(I/(a*pw).sum(1))[:,None]
def util(x,a,s):
    r=(s-1)/s;return ((a**(1/s)[:,None]*x**r[:,None]).sum(1))**(1/r)
def solve(x0,Y,th,a,s,p):
    # production: endowment Y plus a linear technology list handled by total endowment only (pure exchange after the reform)
    f=lambda lp:(lambda p:(ces(p,x0@p+th*((Y-x0.sum(0))@p),a,s).sum(0)-Y)/Y)(np.exp(np.r_[0,lp]))
    from scipy.optimize import root
    for t in range(20):
        r=root(lambda z:f(z)[1:],np.log(p[1:]/p[0]) if t==0 else rng.normal(0,1.5,len(p)-1),tol=1e-12)
        if abs(f(r.x)).max()<1e-8:return np.exp(np.r_[0,r.x])
    return None
def ge():
    n=0;lo=9.;bal=0;mrs=0;rest=0
    for _ in range(1500):
        N,L=int(rng.integers(2,6)),int(rng.integers(2,5));a=rng.dirichlet(np.ones(L),N)+.02;s=rng.uniform(.25,3,N);s[abs(s-1)<.05]=1.1;x=rng.exponential(1,(N,L))+.05;th=rng.dirichlet(np.ones(N));p=np.ones(L)
        for yr in range(6):
            Y=x.sum(0)*(1+rng.uniform(0,.5,L)*(yr<5));q=solve(x,Y,th,a,s,p)
            if q is None:break
            y=ces(q,x@q+th*((Y-x.sum(0))@q),a,s);lo=min(lo,(util(y,a,s)/util(x,a,s)).min()-1);bal=max(bal,abs((y-x).sum(0)@q-(Y-x.sum(0))@q));
            if yr==5:rest=max(rest,abs(y-x).max())
            x=y;p=q;n+=1
    print('general equilibrium with income effects: %d years; least change of utility from year to year %.1e; payments balance to %.1e; largest move in a year without growth %.1e'%(n,lo,bal,rest))
def sellers():
    w=0
    for _ in range(400):
        K=int(rng.integers(2,6));M=rng.normal(size=(K,K));B=M@M.T/K+.3*np.eye(K);a=rng.uniform(2,5,K);c=rng.uniform(0,1.5,K);k=rng.uniform(0,1,K)
        W=lambda Q:a@Q-Q@B@Q/2-c@Q-(k*Q*Q).sum()/2;Q=np.zeros(K)
        for _ in range(20000):
            O=Q.copy()
            for i in range(K):Q[i]=max(0,(a[i]-c[i]-B[i]@Q+B[i,i]*Q[i])/(B[i,i]+k[i]))
            if abs(Q-O).max()<1e-13:break
        r=minimize(lambda q:-W(q),np.ones(K),bounds=[(0,None)]*K,method='L-BFGS-B',options=dict(ftol=1e-15,gtol=1e-10));w=max(w,-r.fun-W(Q))
    print('many sellers paid their contributions, 400 markets with substitutes and complements: total gain at their equilibrium below the largest by at most %.1e'%w)
selffin();ge();sellers()
