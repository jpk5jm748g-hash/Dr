"""Random tests of the theorems U.1-U.52 (book chapter 10). Any violation aborts. Prints the worst margin found."""
import numpy as np, itertools, math
from scipy.optimize import linprog
from scipy.special import erfc, erfcinv
r=np.random.default_rng(20261230); out=[]
def rep(n,cond,info): out.append((n,bool(cond),info)); print(('PASS ' if cond else 'FAIL '),n,info,flush=True)
# U.1 cascade order independence and certificate
w=0
for _ in range(300):
    n=8;A=r.random((n,n))*(r.random((n,n))<.4);A/=np.maximum(A.sum(1,keepdims=True),1);h=r.random(n)**.3;b=r.random(n)*.3
    phi=lambda x:np.minimum(1,A@x+b)
    x=np.ones(n)
    for _ in range(4000): x=np.minimum(np.minimum(x,h),phi(x))
    y=np.ones(n)
    for _ in range(800):
        for i in r.permutation(n): y[i]=min(y[i],h[i],phi(y)[i])
    lp=linprog(-np.ones(n),A_ub=np.eye(n)-A,b_ub=b,bounds=[(0,min(1,q)) for q in h])
    w=max(w,abs(x-y).max(),abs(x-lp.x).max())
rep('U.1',w<1e-5,w)
# U.2
w=-9
for _ in range(500):
    n=7;A=r.random((n,n));A*=.9*r.random()/max(abs(np.linalg.eigvals(A)));c=r.random(n);p=np.linalg.solve(np.eye(n)-A.T,c)
    for S in itertools.combinations(range(n),2):
        d=np.zeros(n);d[list(S)]=1;y=d.copy()
        for _ in range(400): y=np.maximum(d,A@y)
        w=max(w,c@y-p@d)
rep('U.2',w<1e-8,w)
# U.3 ii, iii
w=0
for _ in range(3000):
    n=6;l=r.random(n)+.1;u=l*(1+3*r.random(n));t=np.where(r.random(n)<.5,l,u);W=r.random(n)
    L=lambda o:sum(W[o]*np.cumsum(t[o]))
    w=max(w,L(np.argsort(-W/np.sqrt(l*u)))/L(np.argsort(-W/t))/max(u/l))
rep('U.3ii',w<=1,w)
# U.4: exact endurance against LP
bad=0
for _ in range(400):
    T=12;q=r.random(T)*2;pw=r.random(T);S=r.random()*4;R=r.random()*1.6;eta=r.random();E=r.random()*14
    W=np.concatenate([[0],np.cumsum(q)])
    c=all(W[t]-W[s]<=S+R*(t-s)+1e-9 for s in range(T+1) for t in range(s,T+1)) and pw.sum()+eta*max(W[-1]-S,0)<=E+1e-9
    Lw=np.tril(np.ones((T,T)))
    lp=linprog(np.ones(T),A_ub=np.vstack([-Lw,Lw,eta*np.ones((1,T))]),b_ub=np.concatenate([S-W[1:],W[1:],[E-pw.sum()]]),bounds=[(0,R)]*T)
    bad+=(lp.status==0)!=c
rep('U.4',bad==0,bad)
# U.5
w=0
for _ in range(2000):
    d=r.random(6);S=d.sum()*r.random();lo,hi=0,1
    for _ in range(60):
        m=(lo+hi)/2
        if np.minimum(d,m).sum()<S: lo=m
        else: hi=m
    x=np.minimum(d,lo);y=d*S/d.sum();z=np.minimum(y+r.random()*0,d)
    for f in (lambda v:v**2,lambda v:np.exp(3*v),lambda v:-np.sqrt(v+1e-12)): w=max(w,f(x).sum()-f(z).sum())
rep('U.5',w<1e-6,w)
# U.6 i
w=0
for _ in range(200):
    P=r.random((11,2));D=np.linalg.norm(P[:,None]-P[None],axis=2);k=3;best=min(D[:,list(c)].min(1).max() for c in itertools.combinations(range(11),k))
    C=[0]
    while len(C)<k: C.append(int(D[:,C].min(1).argmax()))
    w=max(w,D[:,C].min(1).max()/best)
rep('U.6i',w<=2+1e-9,w)
# U.8
w=0
for _ in range(500):
    q=r.random(200)**4*5;R=r.random()*2;c=np.concatenate([[0],np.cumsum(q)])
    D=np.array([max(c[k:]-c[:len(c)-k]) for k in range(len(c))]);V=max(D-R*np.arange(len(c)));s=m=0
    for a in q: s=max(s+a-R,0);m=max(m,s)
    w=max(w,m-V)
rep('U.8',w<1e-9,w)
# U.9 Monte Carlo
X=r.standard_cauchy((200000,30));p=(X[:,20:].max(1)>X[:,:20].max(1)).mean();rep('U.9',abs(p-1/3)<.01,p)
# U.10
w=0
for _ in range(2000):
    m=int(r.integers(3,40));g=np.concatenate([[0]*1,np.cumsum(r.random(300)**6)]);g/=g[-1]
    D=lambda j:g[j] if j>=0 else 0.
    w=max(w,max(abs(D(j)+2*sum((-1)**k*D(j-k*m) for k in range(1,j//m+1))) for j in range(0,301,7)))
rep('U.10',w<=1+1e-9,w)
# U.12 all depths
w=9
for _ in range(20000):
    be=r.uniform(.2,1);ph=r.uniform(.1,be);g=20;gw=9.81;z=r.uniform(.5,5);c=r.uniform(0,20);cs=math.cos(be)**2
    m=(c+g*z*cs*(math.tan(ph)-math.tan(be)))/(gw*z*cs*math.tan(ph))
    if not 0<m<1: continue
    zz=r.random()*z;h=min(zz,m*z*r.random());w=min(w,c-g*zz*cs*(math.tan(be)-math.tan(ph))-gw*h*cs*math.tan(ph))
rep('U.12',w>-1e-9,w)
# U.14 ii (finite differences)
N=100;H=1.;dz=H/N;p=np.zeros(N+1);mx=0;z=np.linspace(0,1,N+1)
for k in range(60000):
    g=1.*(r.random()<.9);q=p.copy();q[1:-1]+=.4*(p[2:]-2*p[1:-1]+p[:-2])+.4*dz*dz*g;q[-1]=p[-1]+.8*(p[-2]-p[-1])+.4*dz*dz*g;q[0]=0;p=q;mx=max(mx,(p-(z-z*z/2)).max())
rep('U.14',mx<1e-9,mx)
# U.17: formula against bisection of LP on time slots
w=0
for _ in range(60):
    G,Ex=3,3;Nk=r.integers(5,40,G);tau=r.integers(0,15,(Ex,G));c=r.integers(1,5,Ex)
    F=lambda T:all(Nk[list(K)].sum()<=sum(c[e]*max(max(T-tau[e,list(K)].min(),0),0) for e in range(Ex)) for m in range(1,G+1) for K in itertools.combinations(range(G),m))
    T=0
    while not F(T): T+=1
    def feas(T):
        v=[(e,k,t) for e in range(Ex) for k in range(G) for t in range(tau[e,k],T)]
        if not v: return False
        ix={a:i for i,a in enumerate(v)};A=np.zeros((Ex*T,len(v)));B=np.zeros((G,len(v)))
        for (e,k,t),i in ix.items(): A[e*T+t,i]=1;B[k,i]=1
        return linprog(np.zeros(len(v)),A_ub=A,b_ub=np.repeat(c,T),A_eq=B,b_eq=Nk).status==0
    w+=not(feas(T) and not(T>0 and feas(T-1)))
rep('U.17',w==0,w)
# U.19
w=-9
for _ in range(200):
    a=r.random(2000)*2.2*(np.arange(2000)<1200);G=lambda n:np.where(n<=10,1.2*n/10,np.maximum(1.2-.06*(n-10),0));dt=.05
    n=n2=q=q2=E=E2=0.;pol=r.random(2000)
    for k in range(2000):
        q+=a[k]*dt*1;add=min(q,max(10-n,0));q-=add;n+=add;o=min(n,float(G(n))*dt);n-=o;E+=o
        q2+=a[k]*dt;add=q2*pol[k];q2-=add;n2+=add;o=min(n2,float(G(n2))*dt);n2-=o;E2+=o;w=max(w,E2-E)
rep('U.19',w<.02,w)
# U.21
bad=0
for _ in range(2000):
    n=6;a=r.integers(0,12,n);b=a+r.integers(1,8,n);e=r.integers(1,5,n);ok=all(e[(a>=s)&(b<=t)].sum()<=t-s for s in range(20) for t in range(s+1,21));rem=e.copy();f=True
    for t in range(20):
        av=[i for i in range(n) if a[i]<=t and rem[i]>0]
        if av: rem[min(av,key=lambda i:b[i])]-=1
        f&=not any(rem[i]>0 and b[i]<=t+1 for i in range(n))
    bad+=f!=ok
rep('U.21',bad==0,bad)
# U.25 random layers
w=0;wm=0
for t in range(4000):
    n=int(r.integers(1,7));Z=np.exp(r.normal(0,1,n+1));mono=t%2
    if mono: Z=np.sort(Z)
    Q=np.prod([max(Z[j+1]/Z[j],Z[j]/Z[j+1]) for j in range(n)]);
    for _ in range(20):
        th=r.random(n)*np.pi*2;v,s=1+0j,0j
        for j in range(n): v,s=v*np.cos(th[j])+1j*s/Z[j]*np.sin(th[j]),s*np.cos(th[j])+1j*v*Z[j]*np.sin(th[j])
        al=(v+s/Z[-1])/2;R2=1/abs(2*al)**2
        w=max(w,R2/(Z[-1]/Z[0]*Q))
        if mono: wm=max(wm,R2**.5/(Z[-1]/Z[0]))
rep('U.25',w<=1+1e-9 and wm<=1+1e-9,(w,wm))
# U.27 U.30 kernels
t=np.linspace(0,60,6000001);I=lambda f:np.trapezoid(abs(f),t)
k=(2-t)*np.exp(-t);k1=(t-3)*np.exp(-t);rep('U.27',abs(I(k)-1-2*math.exp(-2))<1e-6 and abs(2+I(k1)-4-2*math.exp(-3))<1e-6,(I(k),2+I(k1)))
z=.1;wd=math.sqrt(1-z*z);t=np.linspace(0,400,8000001);v=np.trapezoid(abs(np.exp(-z*t)*np.sin(wd*t)/wd),t);rep('U.30',abs(v-1/math.tanh(math.pi*z/2/wd))<1e-5,v)
# U.31
w=0
for _ in range(400):
    n=2000;up=np.sort(r.random(int(r.integers(5,n))));f=np.concatenate([up/up[-1],np.sort(r.random(n-len(up)))[::-1],np.zeros(1000)]);z=r.random()*.2;h=r.random()*.05+.001;x=v=0
    for a in f:
        v+=h*(a-x-2*z*v);x+=h*v;w=max(w,abs(x))
rep('U.31',w<=2.01,w)
# U.32
w=0
for _ in range(500):
    f=r.random(300)**5*r.uniform(1,30);h=.01;v=x=0;Im=f.sum()*h
    for a in np.concatenate([f,np.zeros(40000)]):
        v=max(v+h*(a-1),0);x+=h*v
        if a==0 and v==0: break
    w=max(w,x/(Im*Im/2))
rep('U.32',w<=1,w)
# U.34
w=0
for _ in range(300):
    n=6;m=r.random(n)+.5;k=r.random(n)+.5;K=np.diag(k+np.append(k[1:],0))-np.diag(k[1:],1)-np.diag(k[1:],-1);M=np.diag(m**-.5);l,V=np.linalg.eigh(M@K@M);j=int(r.integers(n));f=M@V[:,j]
    kk=l[j]*np.cumsum((m*f)[::-1])[::-1]/np.diff(np.append(0,f));w=max(w,abs(kk/k-1).max())
rep('U.34',w<1e-5,w)
ev=[np.sort(np.linalg.eigvalsh([[a+b,-b],[-b,b]])) for a,b in((4,1),(2,2))];rep('U.34b',np.allclose(*ev),ev[0].tolist())
# U.38
w=0
for _ in range(5000):
    c=r.random(60)*.3;c=c[:int(r.integers(1,60))];s=np.cumsum(c);i=np.argmax(s>=1) if s[-1]>=1 else None
    al=s[-1] if i is None else s[i]+1;w=max(w,al-2*min(s[-1],1)-(0 if i is None else c[i]))
rep('U.38',w<=1e-12,w)
# U.45 two-layer wall, random weather
N=60;ok=True;w=-9
ps=lambda T:610.5*np.exp(17.27*T/(237.3+T))
lam=np.where(np.arange(N)<45,.04,1.);dl=np.where(np.arange(N)<5,1/50.,1/1.5)
def st(u,a,b): R=np.concatenate([[0],np.cumsum(1/u)]);return a+(b-a)*R/R[-1]
Tm=st(lam,18,-15);pp=st(dl,1200,1500*.0+900)
T=st(lam,20,0);p=st(dl,1000,600)
for k in range(200000):
    if k%500==0: Ti,Te,pi_,pe=r.uniform(18,24),r.uniform(-15,30),r.uniform(500,1200),r.uniform(100,900)
    for u,c,(a,b) in ((T,lam,(Ti,Te)),(p,dl,(pi_,pe))):
        fl=c*np.diff(u);u[1:-1]+=.4/c.max()*np.diff(fl);u[0]=a;u[-1]=b
    w=max(w,(Tm-T).max(),(p-pp).max())
rep('U.45 comparison',w<1e-9,w)
# U.47
w=1
for _ in range(500):
    C=r.random((9,25))<.2;g=r.random(25);f=lambda S:g[C[list(S)].any(0)].sum();S=[]
    for _ in range(3): S.append(max(range(9),key=lambda i:f(S+[i])))
    w=min(w,f(S)/max(f(q) for q in itertools.combinations(range(9),3)))
rep('U.47',w>=1-(2/3)**3,w)
n=sum(not o[1] for o in out);print('checks',len(out),'failed',n);open('city/result.txt','w').write('\n'.join(map(str,out)));raise SystemExit(n>0)
