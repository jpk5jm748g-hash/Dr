"""Numerical attack on the theorems of the chapters 'road' and 'home'. Violations must be 0."""
import numpy as np, itertools, math
R=np.random.default_rng(20261225)
def rep(n,v,t):print(f"{n:<58} trials {t:>7}  violations {v}")
# 1 road: any order, any speed, any contest function
v=t=0
for _ in range(4000):
    n=R.integers(3,8);a=R.dirichlet(np.ones(n))*R.uniform(1,50);T=6
    h=np.sort(R.uniform(0,1,(T,n)),0)*a;h[0]=0
    if R.random()<.3:h[:,R.integers(n)]=0
    e=R.uniform(.3,6)
    for r in range(1,n):
        for S in itertools.combinations(range(n),r):
            S=list(S);own=a[S].sum()-h[:,S].sum(1);opp=a.sum()-own
            p=own**e/(own**e+opp**e);w=own>opp
            t+=1;v+=(np.diff(p)>1e-12).any() or (w[1:]>w[:-1]).any()
rep("69.42(i) chance of victory never rises",v,t)
v=t=0
for _ in range(20000):
    f=R.uniform(0,1);k=R.integers(1,9);s=R.uniform(0,1);j=R.uniform(0,1)
    if abs(f-.5)<1e-9:continue
    x=(1-s)*f+s*f**k;y=(1-s)*(1-f)+s*(1-f)**k
    t+=2;v+=(x>y)!=(f>.5);v+=((1-s)*f>(1-s)*(1-f)+j*s) and f<=.5
rep("69.42(iii) equal parts, common force absent or split",v,t)
v=t=0
for _ in range(20000):
    a=R.uniform(0,1);A=a+R.uniform(0,2);H=R.uniform(0,a);r=R.uniform(0,3);q=r+R.uniform(0,2)
    t+=1;v+=(a-H+r>A-a+H+q) and not (a>A-a)
rep("69.42(ii) outside arming matched",v,t)
# 2 keys: exhaustive best replies in reporting game
v=t=0
for _ in range(3000):
    m=R.integers(2,7);z=R.uniform(0,2);G=R.uniform(0,10);r=z+G/m*(1+R.uniform(.001,.5))
    b=R.uniform(0,1,m);b*=G*R.uniform(0,1)/b.sum()   # any offer the buyer can afford
    t+=1;v+=bool((b>=r-z).all())
    B=R.uniform(0,3*z+1);b=R.dirichlet(np.ones(m))*B
    t+=1;v+=bool((b>=B-z).all() and B>m*z/(m-1)+1e-9)
rep("69.43(i),(ii) no affordable offer keeps all silent",v,t)
print("   secrecy of 5000 at h=.01: 10^",round(5000*math.log10(.99),1)," reward 120e12/5000 =",120e12/5000)
# 3 attackers without a name
v=t=0
for _ in range(20000):
    n=R.integers(2,30);g=R.uniform(0,5);s=R.uniform(0,.999/(n-1));D=g/(1-s*(n-1))*(1+R.uniform(1e-6,1))
    oth=R.integers(0,n);t+=1;v+=(g-D+s*(n-1)*(D))>=0
rep("69.44(iii) attack is worse with spite",v,t)
v=t=0
for _ in range(2000):
    n=R.integers(2,8);rho=R.uniform(.05,.95);M=R.uniform(0,1,(n,n));np.fill_diagonal(M,0);M=M/M.sum(0)*rho*R.uniform(0,1,n)
    x=np.zeros(n);x[0]=1;tot=0
    for _ in range(3000):tot+=x.sum();x=M@x
    t+=1;v+=tot>1/(1-rho)+1e-9
rep("69.44(iv) total harm of machines",v,t)
# 4 reserve
v=t=0
for _ in range(3000):
    n=R.integers(2,7);Y=R.exponential(1,(n,R.integers(2,9)));s=Y.sum(0).argmin();x=Y[:,s]
    t+=1;v+=Y.sum(0).min()<Y.min(1).sum()-1e-12
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):t+=1;v+=x[list(S)].sum()<Y[list(S)].sum(0).min()-1e-12
rep("69.45(ii),(iii) pool and core",v,t)
# 5 hatred
v=t=0
for _ in range(40000):
    g,l=R.uniform(0,5,2);h=R.exponential(3);D=R.uniform(0,6);d=(g-D)-h*(D-l)
    t+=2;v+=(d<0)!=(D>(g+h*l)/(1+h));v+=D>max(g,l) and d>=0
    h2=R.exponential(1);h1=R.exponential(1);ang=np.linspace(0,np.pi/2,20001);y1,y2=np.cos(ang),np.sin(ang)
    if _<2000 and abs(h1*h2-1)>.01:t+=1;v+=((y1>h1*y2)&(y2>h2*y1)).any()!=(h1*h2<1)
rep("70.1 deposit and hatred",v,t)
# 6 prejudice: normal tests, normal costs
from math import erf
Phi=lambda x:.5*(1+np.vectorize(erf)(np.asarray(x,float)/2**.5))
v=t=0;ex=None
for _ in range(20000):
    d=R.uniform(.8,3);q,u=R.uniform(.5,2,2);w=R.uniform(1,6);mu=R.uniform(.2,3);sd=R.uniform(.05,.6)
    s=lambda p,uu:d/2-np.log(p*q/((1-p)*uu))/d            # test ~N(d,1) if qualified, N(0,1) if not
    B=lambda S:w*(Phi(S)-Phi(S-d));Gm=lambda x:Phi((x-mu)/sd)
    p=np.linspace(.002,.998,1500);F=Gm(B(s(p,u)))-p;c=np.where(F[:-1]*F[1:]<0)[0]
    st=[i for i in c if F[i]>0]
    if len(st)<2:continue
    root=[]
    for i in(st[0],st[-1]):
        a,b=p[i],p[i+1]
        for _k in range(60):
            m=(a+b)/2
            if Gm(B(s(m,u)))-m>0:a=m
            else:b=m
        root.append(a)
    L,H=root;cc=u*(1-L*(1-H)/((1-L)*H));nxt=float(Gm(B(s(L,u-cc))))
    cost=(1-H)*(1-float(Phi(s(H,u))))*cc
    t+=1;v+=abs(nxt-H)>1e-6 or not 0<cc<u or cost>(1-H)*cc+1e-12
    ex=ex or (L,H,cc/u,nxt,cost)
    if t>=150:break
rep("70.2 one generation: next share equals high point",v,t);print("   example low %.3f high %.3f c/u %.3f next %.3f cost %.4f"%ex)
# 7 weak moment
v=t=0
for _ in range(1500):
    A,p,k=R.uniform(2,6),R.uniform(.1,1),R.uniform(.1,1.5);be=R.uniform(.1,1);x=np.linspace(0,8,8001);V=A*np.log1p(x)-p*x;Hh=k*x*x/2
    xs=x[(V-Hh).argmax()];tax=(1-be)*k*xs;xt=x[(V-tax*x-be*Hh).argmax()];ok=x<=xs+1e-12;xl=x[ok][(V-be*Hh)[ok].argmax()]
    t+=2;v+=abs(xt-xs)>.0021;v+=abs(xl-xs)>1e-9
rep("70.4 tax and limit reach the best use",v,t)
# 8 prison
v=t=0
for _ in range(40000):
    r=R.uniform(.05,.95);r2=R.uniform(0,r);J=R.uniform(1,9);k=R.uniform(0,12)
    W=r*J/(1-r);W2=(k+r2*J)/(1-r2);t+=1;v+=(W2<W)!=(k<(r-r2)*J/(1-r))
    p=R.uniform(.01,.5);d=R.uniform(.3,.98);T=R.integers(1,40);dp=p*(1-d)*d**T/(1-d**T)
    t+=1;v+=abs((p+dp)*(1-d**T)-p*(1-d**(T+1)))>1e-10
rep("70.5 program and certainty",v,t)
# 9 order of reforms: all orders
v=t=0
for _ in range(1500):
    M=R.integers(2,7);y=R.uniform(0,5,M);z=y+R.exponential(1,M)
    def need(o):
        f=0;n=0
        for j in o:n=max(n,y[j]-f);f+=z[j]-y[j]
        return n
    best=min(need(o) for o in itertools.permutations(range(M)));t+=1;v+=abs(need(np.argsort(y))-best)>1e-12
    a=R.normal(.3,1,(6,M));t+=1;v+=np.maximum(0,-a.sum(1)).sum()>np.maximum(0,-a).sum()+1e-12
rep("70.6 small bills first, package",v,t)
# 10 debt
v=t=0
for _ in range(4000):
    Rb=R.uniform(1.001,1.06);s=R.uniform(.02,.08);e=R.uniform(0,.9)*s;bs=(s-e)/(Rb-1)
    b=bs*R.uniform(.2,1);
    for _k in range(200):b=max(0,R.uniform(.97,Rb)*b+R.uniform(0,e)-s)
    t+=1;v+=b>bs+1e-9
    b=bs*1.02
    for _k in range(3000):b=Rb*b+e-s
    t+=1;v+=b<=bs*1.02
rep("70.7(i) ceiling",v,t)
def th(p,e,L):
    f=lambda x:p*np.exp(x*L*(1-p-e))+(1-p)*np.exp(-x*L*(p+e))-1
    a,b=1e-6,1.
    while f(b)<0:b*=2
    while f(a)>0:a/=2
    for _ in range(200):
        m=(a+b)/2
        if f(m)<0:a=m
        else:b=m
    return a
print("   crisis account: p, L, eps, payment, theta, ceiling for 5%, 1%, 0.1% (percent of output); simulated chance at the 5% ceiling")
v=t=0
for p,L,e in((.1,10,.05),(.1,10,.02),(.05,20,.025),(.05,20,.05),(.2,5,.05)):
    q=th(p,e,L);Z=[math.log(1/x)/q for x in(.05,.01,.001)]
    X=np.zeros(20000);hit=np.zeros(20000,bool)
    for _k in range(1500):X+=np.where(R.random(20000)<p,L*(1-p-e),-L*(p+e));hit|=X>=Z[0]
    t+=1;v+=hit.mean()>.05+.005
    print("   ",p,L,e,round((p+e)*L,2),round(q,5),[round(z,1) for z in Z],round(hit.mean(),4))
rep("70.7(iv) bound on the crisis debt",v,t)
print("wars: Angola per year",3700/6.5,"RUF per fighter",25e6/24352,125e6/24352,"Renamo",15e6/20000,"FARC income per fighter",300e6/7000,"offer",650+24*240+8e6/(2e6/650))
# mixed equilibria of the reporting game (69.43): best silence pay against report pay, any beliefs about others
v=t=0
for _ in range(200000):
    m=R.integers(2,9);z=R.uniform(0,2);G=R.uniform(.1,10);r=z+G/m*(1+R.uniform(1e-3,.5));b=R.dirichlet(np.ones(m))*G*R.uniform(0,1)
    sil=R.uniform(.01,1,m)
    P=np.array([np.prod(np.delete(sil,i)) for i in range(m)])
    t+=1;v+=bool((P*b>=P*(r-z)).all())
rep("69.43(i) no mixed equilibrium with a paying buyer",v,t)
v=t=0
for _ in range(50000):
    n=R.integers(3,8);a=R.uniform(0,1,n);h=a*R.uniform(0,1,n);i,j=R.permutation(n)[:2];own=a[i]-h[i];opp=a[j]-h[j]+h.sum()
    t+=1;v+=own>opp and a[i]<=a[j]
rep("69.42(i) attack on one neighbour, others aside",v,t)
