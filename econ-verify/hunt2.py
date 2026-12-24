# Search for counterexamples to the theorems of the two pricing papers and Chapter 67, exact arithmetic. Usage: hunt2.py SEED SECONDS
# Nash paths of a repeated game with observed prices are characterised exactly: a path is an equilibrium path if and only if nobody gains by a
# departure after which the others hold him to the least of his best payoffs (threats need not be credible).
import sys,random,itertools,time
from fractions import Fraction as F
seed=int(sys.argv[1]);limit=float(sys.argv[2]);random.seed(1000+seed);cnt={};bad={}
def ck(n,ok,i=None):
    cnt[n]=cnt.get(n,0)+1
    if not ok:
        bad[n]=bad.get(n,0)+1
        if bad[n]<=2 and not n.startswith('CONTROL'):print('VIOLATION',n,i,flush=True)
fr=lambda a,b,d:F(random.randint(a,b),random.randint(1,d))
def paths(u,G,n,T,d,maxp=250):  # u(k,x): payoff table; yields equilibrium paths of length T
    X=list(itertools.product(*[range(len(g)) for g in G]));dev={};mm=[]
    for k in range(n):
        b={}
        for x in X:
            o=x[:k]+x[k+1:];b[o]=max(b.get(o,u(k,x)),u(k,x))
        dev[k]=b;mm.append(min(b.values()))
    P=list(itertools.product(X,repeat=T))
    if len(P)>maxp:P=random.sample(P,maxp)
    P+=[(x,)*T for x in X]
    for p in P:
        ok=True
        for k in range(n):
            for t in range(T):
                now=sum(d**(s-t)*u(k,p[s]) for s in range(t,T));best=dev[k][p[t][:k]+p[t][k+1:]]+sum(d**(s-t)*mm[k] for s in range(t+1,T))
                if best>now:ok=False;break
            if not ok:break
        if ok:yield p
def ring():
    n=2;gr=[F(i,4) for i in range(5)];c=[random.choice(gr) for _ in range(n)];lam=random.choice([F(0),F(1,2),F(1)]);kap=fr(1,12,3);d=random.choice([F(1,2),F(9,10),F(99,100)])
    rho=[{g:lam*(1-g) for g in gr} for _ in range(n)]
    def win(k,x):
        m=min(x);w=[j for j in range(n) if x[j]==m];return F(1,len(w)) if k in w else F(0)
    def u(k,x):r=[gr[i] for i in x];return win(k,r)*(r[k]-c[k])+rho[k][r[k]]-kap*(r[k]-c[k])**2
    for k in range(n):
        for x in itertools.product(range(5),repeat=n):ck('Ring paper, noise: gain over truth',u(k,x)-rho[k][c[k]]<=(1+lam)**2/(4*kap))
    T=random.choice([1,2,3,4])
    for p in paths(u,[gr]*n,n,T,d):
        W=sum(d**t for t in range(T))
        for k in range(n):
            H=sum(d**t*(gr[p[t][k]]-c[k])**2 for t in range(T))/W
            ck('Ring paper, noise: errors in equilibrium',H<=((1+lam)/kap)**2,(c,lam,kap,d,p));ck('CONTROL noise bound divided by three',H<=((1+lam)/(3*kap))**2)
    # exact audits: truth strictly dominant, for groups as well
    et=F(1,50);n=3;c=[random.choice(gr) for _ in range(n)]
    for x in itertools.product(gr,repeat=n):
        v=[]
        for k in range(n):
            m=min(x);w=[j for j in range(n) if x[j]==m];g=(F(1,len(w)) if k in w else 0)*(x[k]-c[k])+lam*(1-x[k])-(1+lam+et)*abs(x[k]-c[k])-lam*(1-c[k]);v.append(g)
            ck('Ring paper: truth strictly dominant',g<0 or (g==0 and x[k]==c[k]))
        ck('Ring paper: no group gains',sum(v)<=0)
def prices():
    n=2;gr=[F(i,2) for i in range(5)];b=[fr(1,4,1) for _ in range(n)];g=[fr(-3,3,2) for _ in range(n)];a=[F(random.randint(6,14)) for _ in range(n)]
    c=[random.choice(gr) for _ in range(n)];Q=[fr(0,8,2) for _ in range(n)];d=random.choice([F(1,2),F(9,10),F(99,100)])
    er=[{o:fr(-3,3,3) for o in range(5)} for _ in range(n)];om=[max(e.values())-min(e.values()) for e in er]
    loss=lambda k,x:b[k]*(gr[x[k]]-c[k])**2/2
    u=lambda k,x:-loss(k,x)-er[k][x[1-k]]
    # the gain after the settlement is minus the loss: compare with the definition for linear demand
    for x in itertools.product(range(5),repeat=2):
        for k in (0,1):
            D=lambda z:a[k]-b[k]*z+g[k]*gr[x[1-k]];I=lambda lo,hi:(hi-lo)*(D(lo)+D(hi))/2-Q[k]*(hi-lo);p0=F(2)
            A=lambda z:(z-c[k])*(D(z)-Q[k])+I(z,p0);ck('Settlement: gain is minus the loss',A(gr[x[k]])-A(c[k])==-loss(k,x))
    T=random.choice([1,2,3,4])
    for p in paths(u,[gr]*n,n,T,d):
        for k in (0,1):
            l=(1-d)*sum(d**t*loss(k,p[t]) for t in range(T));ck('Small errors, small threats',l<=d*om[k],(b,c,d,p));ck('CONTROL error bound divided by ten',l<=d*om[k]/10)
    er2=[{o:F(0) for o in range(5)} for _ in range(n)];u2=lambda k,x:-loss(k,x)
    for p in paths(u2,[gr]*n,n,min(T,2),d,60):ck('Nothing to lose: price equals cost',all(gr[p[t][k]]==c[k] for t in range(len(p)) for k in (0,1)))
def records():  # many goods, tastes linear in money, arbitrary old trades, arbitrary new prices
    m=random.choice([1,2,3]);n=random.choice([2,3,4]);lam=fr(0,4,2);p0=[fr(1,9,2) for _ in range(m)];p1=[fr(1,9,2) for _ in range(m)]
    q0=[[fr(-5,5,2) for _ in range(m)] for _ in range(n)]
    for j in range(m):q0[-1][j]=-sum(q0[i][j] for i in range(n-1))
    for i in range(n):
        al=[fr(-9,9,2) for _ in range(m)];h=[fr(1,6,2) for _ in range(m)];v=lambda q:sum(al[j]*q[j]-h[j]*q[j]**2/2 for j in range(m))
        q1=[(al[j]-p1[j])/h[j] for j in range(m)];pay=sum((p1[j]-p0[j])*q0[i][j] for j in range(m))
        ck('Payments from records: nobody loses',v(q1)-sum(p1[j]*q1[j] for j in range(m))+pay+lam>=v(q0[i])-sum(p0[j]*q0[i][j] for j in range(m))+lam)
        # moving baseline: income without the reform at prices p2
        p2=[fr(1,9,2) for _ in range(m)];d=[p2[j]-p0[j] for j in range(m)];o0=[(al[j]-p0[j])/h[j] for j in range(m)];z=[(al[j]-p2[j])/h[j] for j in range(m)]
        t=sum((p1[j]-p2[j])*o0[j] for j in range(m))+sum(d[j]**2/h[j] for j in range(m))/2
        ck('Moving baseline',v(q1)-sum(p1[j]*q1[j] for j in range(m))+t>=v(z)-sum(p2[j]*z[j] for j in range(m)))
    # seller with power: Theorem 67 on power without victims, linear demand
    b=fr(1,5,2);a=fr(10,30,2);c=fr(0,3,2);p=c+fr(1,5,2);Q=a-b*p
    if Q>0:
        f=lambda x:(x-c)*(a-b*x)-(x-p)*Q;s=c+(p-c)/2;ck('Power without victims: distance halves',all(f(s)>f(s+e) for e in (F(1,50),F(-1,50),F(1),F(-1))) and f(s)>=f(p))
    # one push without public money
    r=F(random.randint(1,19),20);ga=r/(1+r) # r = root of 1-delta
    lo=F(0);hi=F(1,2)
    for _ in range(60):
        y=(lo+hi)/2
        if 2*y*(1-y)<ga:lo=y
        else:hi=y
    k=fr(1,5,2);G=k*k*b/2;y=lo;ck('One push: share kept and loss',abs(y*k*(1-y)*k*b-ga*G)<F(1,10**9)*(1+G) and (y*k)**2*b/2==y*y*G)
def lottery():  # what a lottery identifies, all draws
    N=random.choice([3,4,5]);X=random.randint(1,N-1);w=[F(1,N)]*N;e=[[fr(-5,5,2) for _ in range(N)] for _ in range(N)];E=F(0);dr=list(itertools.combinations(range(N),X))
    for S in dr:
        y=[sum(e[d][c] for d in S) for c in range(N)];E+=sum(y[c] for c in S)/F(X)-sum(y[c] for c in range(N) if c not in S)/F(N-X)
    E/=len(dr);beta=sum(e[d][c] for d in range(N) for c in range(N))/F(N);sp=sum(e[d][c] for d in range(N) for c in range(N) if c!=d)/F(N)
    ck('Lottery: missing part is the effect on others',beta==E+F(N,N-1)*sp)
def limits():  # compensation with limits of any kind, three people; exact feasibility in the plane
    n=3;G=[A for k in (1,2) for A in itertools.combinations(range(3),k)];x=[random.randint(-3,3) for _ in range(3)]
    kind=random.random()<.5
    if kind:  # decreasing increments: concave in size plus cuts of a network
        a=random.randint(0,3);b=random.randint(max(0,0),2*a);b=min(b,2*a);a=max(a,(b+1)//2);b=min(b,2*a);ok=2*b>=a
        if not ok:return
        cap=[[random.randint(0,2) if i!=j else 0 for j in range(3)] for i in range(3)]
        c={A:(a if len(A)==1 else b)+sum(cap[i][j] for i in range(3) for j in A if i not in A) for A in G}
    else:c={A:random.randint(0,3) for A in G}
    # y0,y1 free, y2=-y0-y1: half planes p*y0+q*y1<=r
    H=[(-1,0,-x[0]),(0,-1,-x[1]),(1,1,-x[2])]
    for A in G:
        v=[1 if i in A else 0 for i in range(3)];H.append((v[0]-v[2],v[1]-v[2],c[A]))
    feas=False
    for (p,q,r),(p2,q2,r2) in itertools.combinations(H,2):
        D=p*q2-q*p2
        if D==0:continue
        y=F(r*q2-q*r2,D);z=F(p*r2-r*p2,D)
        if all(u*y+v*z<=w for u,v,w in H):feas=True;break
    single=all(sum(x[i] for i in A)<=c[A] for A in G) and sum(x)<=0
    def viol():
        for L in WT:
            cov=[sum(l for l,A in zip(L,G) if i in A) for i in range(3)];rhs=sum(l*c[A] for l,A in zip(L,G))
            for th in range(0,min(cov)+1):
                if sum(x[i]*(cov[i]-th) for i in range(3))>rhs:return True
        return sum(x)>0
    ck('Compensation: exact test for any limits',feas==(not viol()),(x,c))
    if kind:ck('Compensation: one group at a time, decreasing increments',feas==single,(x,c))
WT=sorted(itertools.product(range(3),repeat=6),key=sum)
def lotteries():  # rising cost: the middle price gives up at most B(1+LB)L^2R^2/8
    a=fr(10,30,2);b=fr(1,6,3);g=fr(-4,4,3);lam=fr(0,6,3);c0=fr(0,3,2);pm=fr(1,6,1)  # cost c0*q+lam*q^2/2, others' price in [0,pm]
    best=lambda o:(c0+lam*(a+g*o))/(1+lam*b);R=abs(g)*pm;z=(best(F(0))+best(pm))/2
    o=pm*F(random.randint(0,12),12);D=lambda y:a-b*y+g*o
    if min(D(z),D(best(o)))<=0:return
    # gain difference by the derivative (y-c'(D(y)))*(-b), a linear function of y
    h=lambda y:(y-c0-lam*D(y));y0,y1=best(o),z;given=b*(y1-y0)*(h(y0)+h(y1))/2
    ck('Lotteries with rising cost',0<=given<=b*(1+lam*b)*lam**2*R**2/8,(a,b,g,lam))
    # loss at the margin against what is given up, one variable, quadratic aim on [0,D]
    D_=fr(1,6,2);L=fr(1,6,2);al=fr(-9,9,2);cu=L*F(random.randint(0,4),4);u=lambda t:al*t-cu*t*t/2
    x=D_*F(random.randint(0,8),8);xs=D_*F(random.randint(0,8),8);top=max(u(F(0)),u(D_),u(min(max(al/cu,F(0)),D_)) if cu else F(-10**9));r=top-u(x);m=(al-cu*x)*(xs-x)
    ck('Repeated markets: marginal gain against regret',m<=0 or (m*m<=2*L*r*D_**2 if r<=L*D_**2/2 else m<=r+L*D_**2/2),(D_,L,al,cu,x,xs))
t0=time.time()
while time.time()-t0<limit:
    ring();prices()
    for _ in range(5):records();lottery();limits();lotteries()
print('seed',seed)
for k in sorted(cnt):print(f'{k}: {cnt[k]} cases, {bad.get(k,0)} violations')
real=sum(v for k,v in bad.items() if not k.startswith('CONTROL'));print('TOTAL violations of theorems',real);sys.exit(real>0)
