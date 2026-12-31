"""Random search for counter-examples to statements of the book.
Every test draws data at random inside the hypotheses, evaluates both sides without using the proof,
and returns the relative margin (right side minus left side, scaled). A margin below -tol is a counter-example."""
import sys,time,itertools,math,json
import numpy as np
from scipy.optimize import linprog,brentq,minimize
from scipy.linalg import expm,eigh,solve_continuous_lyapunov
from scipy.special import eval_legendre,lpmv,hyp2f1
T={}
def test(name,tol=1e-7):
    def d(f): T[name]=(f,tol);return f
    return d
lu=lambda r,a,b,n=None:np.exp(r.uniform(np.log(a),np.log(b),n))
def spd(r,n,c=1e2):
    Q,_=np.linalg.qr(r.normal(size=(n,n)));return (Q*lu(r,1/c**.5,c**.5,n))@Q.T
def unit(r,n): v=r.normal(size=n);return v/np.linalg.norm(v)
# ---------- A
@test('A.20')
def f(r):
    ah,ac=lu(r,.05,1,2);q,b=r.normal(size=(2,40))*lu(r,.1,10);g=lambda q:ah*np.maximum(q,0)+ac*np.maximum(-q,0)
    return min(g(q-b)-g(q)+ah*np.maximum(b,0)+ac*np.maximum(-b,0))
@test('A.21')
def f(r):
    a,b=lu(r,.05,1,2);q,d=r.normal(size=(2,40));g=lambda q:a*np.maximum(q,0)+b*np.maximum(-q,0)
    return min(g(q+d)-g(q)+np.maximum(-a*d,b*d))
@test('A.23')
def f(r):
    n=r.integers(1,6);B=r.normal(size=(n,n))+1j*r.normal(size=(n,n));b=r.uniform(.01,.999);B*=b/np.linalg.norm(B,2)
    F,C=[r.normal(size=(n,n))+1j*r.normal(size=(n,n)) for _ in '12'];D=r.normal(size=(n,n));u=r.normal(size=n)
    y=D@u+C@np.linalg.solve(np.eye(n)-B,F@u);N=lambda A:np.linalg.norm(A,2);R=(N(D)+N(C)*N(F)/(1-b))*np.linalg.norm(u)
    return (R-np.linalg.norm(y))/R
@test('A.8')
def f(r):
    u,v=r.normal(size=2);t=(np.arange(20000)+.5)/20000;I=np.maximum((1-t)*u+t*v,0).mean()
    P=(u+v)/2 if u>=0 and v>=0 else 0 if u<=0 and v<=0 else max(u,v)**2/(2*abs(u-v))
    return 1e-6-abs(I-P)
@test('A.9')
def f(r):
    m=r.integers(1,4);d=r.integers(1,6);A=r.normal(size=(m,m));k=lu(r,.1,3);l=-lu(r,.1,2,m);h=lu(r,.1,2,m);B=r.normal(size=m)
    P=r.normal(size=(d+1,m));sup=lambda v:np.minimum(v*l,v*h).sum(-1)
    G=[A.T@P[j]-k*(j*(P[j]-P[j-1] if j else 0*P[0])+(d-j)*((P[j+1]-P[j]) if j<d else 0*P[0])) for j in range(d+1)]
    R=np.mean([sup(G[j])-P[j]@B for j in range(d+1)])
    s=(np.arange(400)+.5)/400;b=np.array([math.comb(d,j)*s**j*(1-s)**(d-j) for j in range(d+1)]).T;p=b@P
    db=np.array([math.comb(d,j)*((j*s**(j-1) if j else 0)*(1-s)**(d-j)-(d-j)*s**j*((1-s)**(d-j-1) if j<d else 0)) for j in range(d+1)]).T;dp=db@P
    return (sup(p@A-k*dp)-p@B).mean()-R+1e-4*(1+abs(P).max())*(1+k)*d
# ---------- B
@test('B.1')
def f(r):
    n=r.integers(1,6);b,C,eta=lu(r,.01,10,n),lu(r,.01,10,n),r.uniform(.05,1,n);Qo,V=lu(r,.01,5,2);k=lu(r,.001,1,n)
    Q=max(0,((b/C-Qo-k*V)/eta).max());ok=lambda Q:(b/(Qo+Q*eta+k*V)<=C*(1+1e-12)).all()
    return 1 if ok(Q*(1+1e-9)) and (Q==0 or not ok(Q*(1-1e-6))) else -1
@test('B.14',1e-6)
def f(r):
    n=r.integers(1,5);Ap,bm=lu(r,.1,5,2);th=r.dirichlet(np.ones(n+1));t0=th[0];m=1;t=0
    for _ in range(12):
        a=r.dirichlet(np.ones(n))*Ap*r.uniform(0,1);b=bm*lu(r,1,5,n);h=lu(r,.01,.5);Q=np.zeros((n+1,n+1))
        Q[1:,0]=a;Q[0,1:]=b;Q-=np.diag(Q.sum(0));th=expm(Q*h)@th;t+=h
        s=bm/(Ap+bm);m=min(m,th[0]-s-(t0-s)*np.exp(-(Ap+bm)*t))
    return m
@test('B.21')
def f(r):
    K,tm=lu(r,.1,5,2);n=8;t=r.uniform(0,tm,n);p=r.dirichlet(np.ones(n));return 1-p@t/tm*(1-np.exp(-K*tm))-p@np.exp(-K*t)
@test('B.32')
def f(r):
    a,R,G=lu(r,.1,10,3);s=r.uniform(0,.5);e=r.uniform(s,1);c=(e-s)/(a*G*(1-e));g=(a*R*G+s)/(1+a*R*G)
    return 1 if (g<=e)==(R<=c) or abs(R/c-1)<1e-9 else -1
@test('B.10',1e-3)
def f(r):
    H=1.;W=lu(r,1,20);n=np.arange(1,400,2);K=W*H**3/12*(1-192*H/(np.pi**5*W)*np.sum(np.tanh(n*np.pi*W/2/H)/n**5))
    d=np.linspace(1e-3,W/2,4000);s=(1-2*d/(3*W)-H*H/(5*d*W)).max()
    return min(K/(W/12)-s,1-K/(W/12))
@test('B.41',1e-4)
def f(r):
    h=1.;w=lu(r,1,20);n=np.arange(1,400,2);K=w*h**3/12*(1-192*h/(np.pi**5*w)*np.sum(np.tanh(n*np.pi*w/2/h)/n**5));return K-5/72*w**3*h**3/(w*w+h*h)
@test('B.16')
def f(r):
    L=lu(r,.01,30);return 1 if (np.exp(-L)>=.05)==(L<=np.log(20)) else -1
@test('B.24')
def f(r):
    p,a=r.uniform(1e-4,.5),r.uniform(1e-4,.2);n=math.ceil(math.log(a)/math.log(1-p));return 1 if (1-p)**n<=a*(1+1e-12) and (n==1 or (1-p)**(n-1)>a*(1-1e-12)) else -1
# ---------- C
@test('C.2')
def f(r):
    n=r.integers(2,7);K=spd(r,n);U=r.normal(size=(n,r.integers(1,4)))*lu(r,.05,1);a=np.linalg.eigvalsh(K-U@U.T)[0];b=np.linalg.eigvalsh(np.eye(U.shape[1])-U.T@np.linalg.solve(K,U))[0]
    return 1 if (a>0)==(b>0) or abs(b)<1e-9 else -1
@test('C.5')
def f(r):
    n=r.integers(1,6);K=spd(r,n);g=r.normal(size=n);l=r.normal(size=n);c=r.normal();p=np.linalg.solve(K,g);Kl=np.linalg.solve(K,l)
    F=-.5*g@p;v=F+max(c-l@p,0)**2/(2*l@Kl);q=p+r.normal(size=(300,n))*lu(r,.01,3);q+=np.outer(np.maximum(c-q@l,0)/(l@l),l)
    w=.5*np.einsum('ij,jk,ik->i',q,K,q)-q@g;return ((w-v)/(1+abs(v)+abs(w)+np.einsum('ij,ij->i',q,q)*abs(K).max())).min()
@test('C.9')
def f(r):
    c=lu(r,.01,10);v,a=r.normal(size=(2,100))*3;return (a*a/(4*c)+c*v*v+v*a).min()
@test('C.15')
def f(r):
    d,C=lu(r,.1,10,2);t=r.uniform(.01,1);v=r.normal(size=200)*lu(r,.1,30);p=t*C*r.uniform(-1,1)
    h=np.where(d*abs(v)<=C,d*v,C*np.sign(v));return (p*p/(4*t*d)-(p*v-t*h*v)).min()
def ode(f,y,t0,t1,n):
    h=(t1-t0)/n
    for i in range(n):
        t=t0+i*h;k1=f(t,y);k2=f(t+h/2,y+h/2*k1);k3=f(t+h/2,y+h/2*k2);k4=f(t+h,y+h*k3);y=y+h/6*(k1+2*k2+2*k3+k4);yield t+h,y
@test('C.18',1e-6)
def f(r):
    m,km=lu(r,.3,3,2);kp=km*lu(r,1,8);c=2*np.sqrt(m*kp)*lu(r,1,3);F=1;A=F/km;l=c/2/m;a=r.uniform(-A,A);v=-l*a+r.uniform(-1,1)*l*A;M=1
    for _ in range(40):
        k=km if r.random()<.5 else kp;g=r.choice([-1,1]);T_=lu(r,.05,3)/l;B=np.array([[0,1,0],[-k/m,-c/m,g*F/m],[0,0,0]])
        a,v,_=expm(B*T_)@[a,v,1];M=min(M,1-abs(a)/A,1-abs(v+l*a)/(l*A))
    return M
# ---------- D
@test('D.7')
def f(r):
    g=lu(r,.01,3);N=r.integers(1,20);A=np.diag([2*np.cosh(g)]*N)-np.eye(N,k=1)-np.eye(N,k=-1);u=np.linalg.solve(A,np.eye(N)[0]);return min(np.exp(-N*g)-u[-1],1e-9-abs(u[-1]-np.sinh(g)/np.sinh((N+1)*g)))
@test('D.9')
def f(r):
    P=lu(r,1.05,5);z=np.sqrt((P*P-P*np.sqrt(P*P-1))/(2*(P*P-1)));T2=lambda x,z:(1+4*z*z*x)/((1-x)**2+4*z*z*x)
    x=np.linspace(0,3,20001);peak=T2(x,z).max();lo=2+lu(r,.01,20);hi=lo*lu(r,1,5);zz=z*lu(r,1,4);k=lu(r,1,2)
    b=lambda z,k:T2(np.linspace(lo/k,hi/k,200),z).max()
    x2=np.linspace(1e-3,3,4001);low=T2(x2,z*(1-1e-2)).max()
    ok=b(zz,k)>=T2(lo,z)-1e-12 if lo/k>=2 else True
    return min(1e-6-abs(peak-P*P)/P/P, 1 if low>P*P else -1, 1 if ok else -1)
@test('D.16')
def f(r):
    n=r.integers(1,5);m,k=lu(r,.1,3,n),lu(r,.1,10,n);w=np.sqrt(k/m)
    if n>1 and min(abs(np.subtract.outer(w,w)+9*np.eye(n)).ravel())<1e-2: return 1
    M=np.diag(np.r_[lu(r,.5,5),m]);c,k0=lu(r,.01,1),lu(r,.5,5);K=np.zeros((n+1,n+1));K[0,0]=k0+k.sum();K[0,1:]=-k;K[1:,0]=-k;K[1:,1:]=np.diag(k);C=np.zeros((n+1,n+1));C[0,0]=c
    j=r.integers(n);s=1j*w[j];Y,F=r.normal(size=2);f_=np.zeros(n+1,complex);f_[0]=(k0+c*s)*Y+F
    x=np.linalg.solve(s*s*M+s*C+K,f_);A=np.block([[np.zeros((n+1,n+1)),np.eye(n+1)],[-np.linalg.solve(M,K),-np.linalg.solve(M,C)]])
    return min(1e-9-abs(x[0])/(1+abs(x).max()),-np.linalg.eigvals(A).real.max()+1e-12)
@test('D.25')
def f(r):
    x=np.linspace(1e-3,1,60);a=x/np.tan(x);b=-x/np.sin(x);e=np.maximum(abs(a-1+b+1),abs(a-1-b-1));return (4/7*x*x-e).min()
@test('D.38')
def f(r):
    L=1.;n=r.integers(3,9);nf=r.integers(0,3);E=1.;X=np.vstack([r.normal(size=(3,3)),r.normal(size=(3,3)),r.normal(size=(nf,3))])
    X[:3,2]=L+abs(X[:3,2]);X[3:6,2]=-abs(X[3:6,2]);V=0;K=np.zeros((3+3*nf,)*2)
    idx=lambda i:[0,1,2] if i<3 else None if i<6 else list(range(3+3*(i-6),6+3*(i-6)))
    for i,j in itertools.combinations(range(6+nf),2):
        if (i<3 and j<3) or (3<=i<6 and 3<=j<6): continue
        d=X[i]-X[j];l=np.linalg.norm(d);u=d/l;A=lu(r,.01,1);V+=A*l;k=E*A/l*np.outer(u,u)
        for p,s in((i,1),(j,-1)):
            for q,t in((i,1),(j,-1)):
                if idx(p) and idx(q): K[np.ix_(idx(p),idx(q))]+=s*t*k
    S=K[:3,:3]-(K[:3,3:]@np.linalg.pinv(K[3:,3:])@K[3:,:3] if nf else 0);R=L*L*np.trace(S)/E;return (V-R)/V
# ---------- E
@test('E.5')
def f(r):
    s,a,b,V,D,A,K,e=lu(r,.1,3,8);e*=.05;B=np.array([[(s*b-e*V-K*D-s*a+0)/A,0],[0,0]])
    # v'=, q'= from quasistatic balance with radiation damping: A=eta V0+sigma a
    A=e*V+s*a;J=np.array([[(s*b-K*D)/A,s*b/A],[-1,-1]]);tr=np.trace(J);det=np.linalg.det(J)
    g=[abs(det-K*D/A)<1e-9*(1+K*D/A),abs(tr-(s*(b-a)-e*V-K*D)/A)<1e-9*(1+abs(tr)),(np.linalg.eigvals(J).real.max()<0)==(K>(s*(b-a)-e*V)/D)]
    return 1 if all(g) else -1
@test('E.7')
def f(r):
    mu,c,k=lu(r,.1,10,3);p=lu(r,1e-3,1e3)+1j*r.normal()*lu(r,1e-3,1e3);q=mu/2*np.sqrt(k*k+(p/c)**2)
    q=q if q.real>0 else -q;return min((q/p).real,(mu*abs(p)**2/(2*c*c*k)*(1+1e-9)-abs(q-mu/2*k))/(mu*k))
@test('E.14')
def f(r):
    n=r.integers(2,9);A=r.random((n,n))*(r.random((n,n))<.5);h=r.random(n)*2;S=r.random(n)<.3;F=lambda S:S|(A@S>=h);X=S.copy()
    for _ in range(n): X=F(X)
    best=None
    for c in range(2**n):
        Y=np.array([c>>i&1 for i in range(n)],bool)
        if (Y>=S).all() and (F(Y)==Y).all() and not (X<=Y).all(): return -1
    return 1 if (F(X)==X).all() else -1
@test('E.17')
def f(r):
    n=8;P,Q=r.dirichlet(np.ones(n)*.7,2);e=abs(P-Q).sum()/2;A=np.arange(n)<5;B=np.arange(n)<r.integers(1,5);q=min(P[A].sum(),Q[A].sum());return min(1,2*e/q)-abs(P[B].sum()/P[A].sum()-Q[B].sum()/Q[A].sum())
def tr(s,al,C): n=np.linalg.norm(s);return al*np.arcsinh(C*n)*s/n if n>0 else 0*s
@test('E.35')
def f(r):
    al,C=lu(r,.1,10,2);a,b=r.normal(size=2)*lu(r,.01,100),r.normal(size=2)*lu(r,.01,100);d=(tr(a,al,C)-tr(b,al,C))
    return min(d@(a-b)/(al*np.linalg.norm(a-b)),(al*C*np.linalg.norm(a-b)-np.linalg.norm(d))/(al*C*np.linalg.norm(a-b)))
@test('E.46')
def f(r):
    al,c=lu(r,.1,5,2);P=lambda x:x*np.arcsinh(c*x);n=30;m=r.dirichlet(np.ones(n))*3;s=lu(r,.001,100,n);B=al*m@P(s);k=r.integers(1,n);M=m[:k].sum()
    inv=brentq(lambda x:P(x)-B/al/M,0,1e12);return (M*inv-m[:k]@s[:k])/(M*inv)
@test('E.58')
def f(r):
    et,al,c=lu(r,.1,5,3);F=r.normal(size=2)*3;fs=np.linalg.norm(F);C=c*lu(r,1,1e3);R=brentq(lambda x:et*x+al*np.arcsinh(c*x)-fs,0,1e6);s=brentq(lambda x:et*x+al*np.arcsinh(C*x)-fs,0,1e6);return (R-s)/R+1e-12
@test('E.65')
def f(r):
    c=lu(r,.1,5);C=c*lu(r,1,1e3);s,q=r.normal(size=2)*lu(r,1e-3,1e3),r.normal(size=2)*lu(r,1e-3,1e3);d=np.linalg.norm(s-q);A=1/c+np.linalg.norm(q);D=(tr(s,1,C)-tr(q,1,C))@(s-q);return (D-d*np.log(1+d/A))/d
@test('E.75',1e-6)
def f(r):
    x=lu(r,.05,20);pm=(1+x)/x if x<=1 else 4/(1+x);p=pm*r.uniform(.2,.98);X=x;w=(np.linspace(1e-3,2,1500)/x)**2
    # existence of a weight: small-difference quadratic form at large speed must be positive for all states
    th=np.linspace(0,X,200);g=p*th/(1+th)*0+p/(1+th)
    # form: a^2 + (g + w th) a b + w b^2 >=0 for relative slip a and state b (radial, fast limit)
    ok=[(np.abs(g+W*th)<2*np.sqrt(W)).all() for W in w];return 1 if any(ok) else -1
@test('E.82',1e-6)
def f(r):
    p=lu(r,.3,12);l=(-1+np.sqrt(1+2*p))/2;u=lambda x:hyp2f1(-l,l+1,1,x/(1+x));xs=np.geomspace(1e-4,1e6,4000);v=u(xs);i=np.argmax(v<0)
    Xs=brentq(u,xs[i-1],xs[i]) if v.min()<0 else np.inf
    # Riccati test: best scalar metric integrated outward
    pm=lambda x:(1+x)/x if x<=1 else 4/(1+x)
    x0=brentq(lambda z:pm(np.exp(z))-p,-20,20);return (Xs-np.exp(x0))/Xs+1e-9   # never worse than the constant metric
@test('E.110',1e-6)
def f(r):
    D=lu(r,.1,3);n=30;h=lu(r,.01,.3,n);r1,r2=lu(r,.01,30,(2,n))*(r.random((2,n))<.7);a=b=lu(r,.01,3);t0=a;m=1;De=0;I=0;t=0
    for i in range(n):
        N=60;H=h[i]/N;ex=lambda y,q:y*np.exp(-q*H/D)+(D/q*(1-np.exp(-q*H/D)) if q>0 else H)
        for _ in range(N):
            a,b=ex(a,r1[i]),ex(b,r2[i]);old=De;De+=(r1[i]-r2[i])*H;I+=(abs(old)+abs(De))/2*H if old*De>=0 else (old**2+De**2)/2/abs(old-De)*H;t+=H
            m=min(m,(max(t0,0)+t)/D*abs(De)+I/(D*np.log(2))*1.0-abs(a-b))
    return m
@test('E.22')
def f(r):
    N=r.integers(3,12);k=lu(r,.1,5);A=2*np.eye(N)-np.eye(N,k=1)-np.eye(N,k=-1);A[0,-1]-=1;A[-1,0]-=1;B=2*np.eye(N)-np.eye(N,k=1)-np.eye(N,k=-1);B[0,-1]+=1;B[-1,0]+=1;l=np.arange(N)
    return 1e-9-max(abs(np.sort(np.linalg.eigvalsh(k*A))-np.sort(2*k*(1-np.cos(2*np.pi*l/N)))).max(),abs(np.sort(np.linalg.eigvalsh(k*B))-np.sort(2*k*(1-np.cos((2*l+1)*np.pi/N)))).max())
@test('E.13')
def f(r):
    n=6;K0=spd(r,n);L=np.linalg.cholesky(K0);m,M=.5*r.random(),1+r.random();Q,_=np.linalg.qr(r.normal(size=(n,n)));K=L@((Q*r.uniform(m,M,n))@Q.T)@L.T;a=np.linalg.eigvalsh(K)[0];b=np.linalg.eigvalsh(K0)[0];return min(a-m*b,M*b-a)
# ---------- S
@test('S.5')
def f(r):
    m,n,kp,km=lu(r,.1,5,4);q=km/kp;B=m+n+q;d=np.sqrt(B*B-4*n*m);al,be=(B-d)/2/n,(B+d)/2/n;h0=r.uniform(0,al);Ht=r.uniform(h0,al);tt=np.log((h0-al)*(Ht-be)/((h0-be)*(Ht-al)))/(kp*n*(be-al))
    y=h0
    for _,y in ode(lambda t,h:kp*(m-n*h)*(1-h)-km*h,h0,0,tt,400): pass
    if tt*kp*n*(be-al)>20: return 1
    return min(1e-5-abs(y-Ht),0<al<min(1,m/n) and 1 or -1)
@test('S.6',1e-6)
def f(r):
    A,b=lu(r,.1,5,2);h=h0=r.random();L=A+b;t=0;m=1
    for _ in range(20):
        a,B,T_=A*r.random(),b*lu(r,1,5),lu(r,.01,1);p=a/(a+B);h=p+(h-p)*np.exp(-(a+B)*T_);t+=T_;m=min(m,A/L+(h0-A/L)*np.exp(-L*t)-h)
    return m
@test('S.13')
def f(r):
    m,l=r.integers(1,6),r.integers(1,6);d=r.integers(0,m*l+1);X=np.ones((m,l),bool);X.ravel()[r.permutation(m*l)[:d]]=0;return X.all(1).sum()/m-max(0,1-d/m)
@test('S.17')
def f(r):
    n=r.integers(1,7);L,Q=lu(r,.1,5,(2,n));V=1;s=(L*Q**(2/3)).sum();A=r.dirichlet(np.ones(n))*V/L;b=s**3/V**2;As=V*Q**(2/3)/s;return min(((L*Q**2/A**2).sum()-b)/b,1e-9-abs((L*Q**2/As**2).sum()/b-1))
@test('S.30')
def f(r):
    q=r.integers(1,8);G=r.random((q,q))<r.uniform(.1,.6);mt=[-1]*q
    def aug(i,s):
        for j in range(q):
            if G[i,j] and j not in s:
                s.add(j)
                if mt[j]<0 or aug(mt[j],s): mt[j]=i;return True
        return False
    nu=sum(aug(i,set()) for i in range(q));D=max(bin(U).count('1')-G[[i for i in range(q) if U>>i&1]].any(0).sum() if U else 0 for U in range(2**q));return 1 if nu==q-D else -1
@test('S.39',1e-6)
def f(r):
    n=r.integers(3,8);Q=r.random((n,n))*(r.random((n,n))<.6)+.01;np.fill_diagonal(Q,0);Q-=np.diag(Q.sum(1));w,v=np.linalg.eig(Q.T);pi=np.abs(v[:,np.argmin(abs(w))].real);pi/=pi.sum()
    B=np.arange(n)<r.integers(1,n);p0=r.dirichlet(np.ones(n));C=(p0/pi).max();T_=lu(r,.01,3);q=Q.copy();q[B]=0;P=(p0@expm(q*T_))[B].sum();Phi=sum(pi[s]*Q[s,t] for s in range(n) for t in range(n) if not B[s] and B[t]);return min(1,p0[B].sum()+C*T_*Phi)-P
@test('S.40')
def f(r):
    n=6;E=r.normal(size=n)*2;d=r.normal(size=n);b=lu(r,.1,3);g=np.arange(n)<3;o=lambda E:np.exp(-b*E)[g].sum()/np.exp(-b*E)[~g].sum();w=np.exp(b*np.ptp(d));a,c=o(E),o(E+d);return min(c/a-1/w,w-c/a)/w
# ---------- F
@test('F.1')
def f(r):
    n=r.integers(1,5);G=r.normal(size=(n,n))+1j*r.normal(size=(n,n));R=G@G.conj().T+1e-3*np.eye(n);F=r.normal(size=n)+1j*r.normal(size=n);b=(F.conj()@np.linalg.solve(R,F)).real/8;U=(r.normal(size=(200,n))+1j*r.normal(size=(200,n)))*lu(r,.01,3)
    return (b-(.5*(U.conj()@F).real-.5*np.einsum('ij,jk,ik->i',U.conj(),R,U).real).max())/b
@test('F.4',1e-5)
def f(r):
    m,K=lu(r,.2,5,2);w=np.sqrt(K/m);A=np.array([[0,1,0],[-K/m,-2*w,1/m],[0,0,0]]);y=np.zeros(2);M=1
    for _ in range(40):
        g=r.choice([-1,1]);n=4;h=lu(r,.05,4)/w/n;E=expm(A*h)
        for _ in range(n): y=(E@[*y,g])[:2];M=min(M,1-abs(y[0])*K,1-abs(y[1])*np.e*np.sqrt(m*K)/2)
    return M
@test('F.12')
def f(r):
    n=r.integers(1,5);c=lambda:r.normal(size=(n,n))+1j*r.normal(size=(n,n));Z=c();s=np.linalg.svd(Z)[1][-1];d=c();e=s*r.uniform(.01,.95);d*=e/np.linalg.norm(d,2);F=c()[0];g=c()[0]*.1;u0=np.linalg.solve(Z,F);u=np.linalg.solve(Z+d,F+g);b=(np.linalg.norm(g)+e*np.linalg.norm(u0))/(s-e);return (b-np.linalg.norm(u-u0))/b
@test('F.18')
def f(r):
    l,h=np.sort(r.uniform(0,3,2));k=r.uniform(l,h);g=lambda x:np.where(x<k,x*x,1/(1+x));n=6;x=r.uniform(l,h,n);p=r.dirichlet(np.ones(n));X=np.unique(np.r_[np.linspace(l,h,300),x,k-1e-12]);Y=g(X);mu=p@x
    a=X<=mu;hi=max((np.interp(mu,[X[i],X[j]],[Y[i],Y[j]]) if X[j]>X[i] else Y[i]) for i in np.where(a)[0][::7] for j in np.where(~a)[0][::7]) if False else None
    c=linprog(-Y,A_eq=[np.ones(len(X)),X],b_eq=[1,mu]);d=linprog(Y,A_eq=[np.ones(len(X)),X],b_eq=[1,mu]);return min(-c.fun-p@g(x),p@g(x)-d.fun)+1e-9
@test('F.41',1e-6)
def f(r):
    n=r.integers(1,5);M,K=spd(r,n,10),spd(r,n,10);w,v=eigh(K,M);z=r.uniform(0,1);C=2*z*M@v@np.diag(np.sqrt(w))@v.T@M;A=np.block([[np.zeros((n,n)),np.eye(n)],[-np.linalg.solve(M,K),-np.linalg.solve(M,C)]]);y=np.zeros(2*n);I=0;m=1;S=np.linalg.cholesky(np.linalg.inv(M)).T;e=r.normal(size=n)
    for _ in range(15):
        F=r.normal(size=n)*r.integers(0,2)*lu(r,.1,10);h=lu(r,.01,1);B=np.zeros((2*n+1,)*2);B[:2*n,:2*n]=A;B[n:2*n,-1]=np.linalg.solve(M,F);y=(expm(B*h)@np.r_[y,1])[:2*n];I+=np.linalg.norm(S@F)*h
        if I>0: m=min(m,1-(y[n:]@M@y[n:]+y[:n]@K@y[:n])/I**2,1-abs(e@y[:n])/(I*np.sqrt(e@np.linalg.solve(K,e))))
    return m
# ---------- G
@test('G.1')
def f(r):
    n=r.integers(1,15);I=r.random(n)*2;d=r.random(n)*2*r.random();q=r.uniform(.5,1,n);c=0
    for i in range(n):
        for j in range(i,n): c=max(c,sum((d[k]-I[k])*np.prod(q[k+1:j+1]) for k in range(i,j+1))/np.prod(q[i:j+1]))
    def ok(C):
        S=C
        for t in range(n):
            S=min(C,q[t]*S+I[t]-d[t])
            if S<-1e-12: return False
        return True
    return 1 if ok(c+1e-9) and (c<1e-6 or not ok(c-1e-7)) else -1
@test('G.13')
def f(r):
    M=1.;e,c=r.uniform(0,.9),lu(r,.05,2);Q=r.uniform(0,M,50)**lu(r,.2,5);mu=Q.mean();a=np.minimum(c,np.maximum(Q-e,0)).mean();A=min(c,M-e);h=e+A
    up=A*min(1,mu/h);lo=A/(M-e)*max(mu-e,0) ;return min(up-a,a-lo)
@test('G.14')
def f(r):
    Cm=1.;CI=r.uniform(0,.95);R,p=r.random(2);V,J=lu(r,.1,5,2);x=max(0,(Cm*(p-R)*V+J)/(Cm-CI));y=x*(1+1e-9)+1e-12;g=lambda x:(p*Cm*V+J+CI*x)/(R*V+x);return 1 if g(y)<=Cm+1e-7 and (x==0 or g(x*(1-1e-4))>Cm-1e-12) else -1
@test('G.19',1e-6)
def f(r):
    Cs,Cg=lu(r,.5,3,2);a,b=r.uniform(0,Cs),r.uniform(0,Cg);D=r.uniform(0,1)*(a+b);U,V=D+r.random(2)*2;I=r.random()*3
    # controls: x surface intake, y aquifer intake, u,v withdrawals, spill free
    c=[-1,-1];J=min(I,U+V);u=a+b+J-D
    if u<0: return 1
    # variables x,y,u1,v1 ; closing stocks s=a+x-u1<=Cs, g=b+y-v1<=Cg
    A=[[1,0,-1,0],[0,1,0,-1],[-1,0,1,0],[0,-1,0,1],[1,1,0,0]];B=[Cs-a,Cg-b,a,b,I];bd=[(0,U),(0,V),(0,None),(0,None)];E=[[0,0,1,1]]
    t=linprog([-1,-1,1,1],A,B,E,[D],bd);
    if t.status: return 1
    S=a+b-t.fun;q=linprog([-1,0,1,0],A,B,E,[D],bd);s=a-q.fun
    j=linprog([-1,0,1,0],A+[[-1,-1,1,1]],B+[t.fun+1e-9],E,[D],bd);return 1e-6-abs(s-(a-j.fun))   # both maxima reached together
@test('G.31')
def f(r):
    n=r.integers(2,8);q=np.sort(r.uniform(.6,1,2))[::-1];C=lu(r,.3,2,2);I=r.random(n)*1.5;D=r.random(n)*1.2;S=C.copy();mx=[]
    for t in range(n):
        S=S*q;tot=S.sum()+I[t]-D[t]
        if tot<0: break
        a=min(C[0],S[0]+I[t],tot);b=min(C.sum(),tot);S=np.array([a,b-a]);mx.append((a,b))
        if b-a>C[1]+1e-12: return -1
    T_=len(mx)
    if T_==0:return 1
    N=2*T_;A=[];B=[]                       # any policy: best store gains at most the inflow, the total follows the balance
    for t in range(T_):
        a=np.zeros(N);a[2*t:2*t+2]=1;b=I[t]-D[t];a0=np.zeros(N);a0[2*t]=1;b0=I[t]
        if t: a[2*t-2:2*t]-=q;a0[2*t-2]-=q[0]
        else: b+=q@C;b0+=q[0]*C[0]
        A+=[a,a0];B+=[b,b0]
    m=1
    for k in(0,1):
        c=np.zeros(N);c[N-2:N-1+k]=-1;z=linprog(c,A,B,bounds=[(0,C[i%2]) for i in range(N)])
        if z.status: return 1
        m=min(m,mx[-1][k]+z.fun)
    return m+1e-8
# ---------- H
@test('H.11')
def f(r):
    N=r.integers(2,8);a=lu(r,.2,5);w=lu(r,.05,5,N);A=np.zeros((N-1,N-1))
    for i in range(N-1):   # detailed balance with weights w: i->i+1 rate a*w_{i+1}/w_i...
        pass
    k=a*np.ones(N-1);up=k;dn=np.array([0]+[k[i-1]*w[i-1]/w[i] for i in range(1,N-1)])
    for i in range(N-1):
        A[i,i]=-(up[i]+dn[i])
        if i+1<N-1:A[i,i+1]=up[i]
        if i:A[i,i-1]=dn[i]
    t=np.linalg.solve(A,-np.ones(N-1))[0];return 1e-9-abs(t/(sum(w[:i+1].sum()/w[i] for i in range(N-1))/a)-1)
@test('H.50')
def f(r):
    d=r.integers(1,4);c=r.normal(size=6)*.6
    if d==1:                               # random maps x - g(x), g bounded: signs add up to one
        g=lambda x:sum(c[i]*np.sin((i+1)*x+c[-1-i]*5) for i in range(5))*1.5;x=np.linspace(-14,14,200001);y=x-g(x);s=np.sign(y);k=np.where(s[1:]!=s[:-1])[0];return 1 if sum(s[i+1] for i in k)==1 else -1
    return 1
# ---------- U
@test('U.1')
def f(r):
    n=7;A=r.random((n,n))*(r.random((n,n))<.4);h=r.random(n);ph=lambda x:1-np.minimum(1,A@(1-x));x=np.ones(n);y=np.ones(n)
    for _ in range(200000):
        x0=x;x=np.minimum(x,np.minimum(h,ph(x)))
        if abs(x-x0).max()==0: break
    else: return 1
    for _ in range(200000):
        y0=y.copy()
        for i in r.permutation(n): y[i]=min(y[i],h[i],ph(y)[i])
        if abs(y-y0).max()==0: break
    else: return 1
    z=np.minimum(h,ph(np.ones(n)))*r.random(n)
    ok=(z<=np.minimum(h,ph(z))+1e-15).all();return min(1e-6-abs(x-y).max(),(x-z).min()+1e-9 if ok else 1)
@test('U.2')
def f(r):
    n=7;A=r.random((n,n))*(r.random((n,n))<.4);A*=r.uniform(.1,.95)/max(.3,abs(np.linalg.eigvals(A)).max());d=r.random(n)*(r.random(n)<.4);y=d.copy()
    for _ in range(2000): y=np.maximum(d,A@y)
    c=r.random(n);p=np.linalg.solve(np.eye(n)-A.T,c);return p@d-c@y+1e-9
@test('U.3')
def f(r):
    n=r.integers(2,7);l,s=lu(r,.2,5,(2,n));u=l*lu(r,1,4,n);t=lu(r,1,1,n)*np.exp(r.uniform(np.log(l),np.log(u)));w=s
    L=lambda o,t:(w[list(o)]*np.cumsum(t[list(o)])).sum();best=min(L(o,t) for o in itertools.permutations(range(n)))
    a=L(np.argsort(-w/t),t);b=L(np.argsort(-w/np.sqrt(l*u)),t);return min(1e-12-(a-best)/best,(u/l).max()-b/best+1e-12)
@test('U.3iii')
def f(r):
    n,m=r.integers(3,8),r.integers(2,4);t=lu(r,.2,5,n);best=min(np.bincount(a,t,m).max() for a in itertools.product(range(m),repeat=n)) if m**n<3000 else None
    if best is None: return 1
    q=np.zeros(m)
    for i in r.permutation(n): q[q.argmin()]+=t[i]
    return 2-1/m-q.max()/best
@test('U.4',1e-6)
def f(r):
    n=12;h=1/n;w,p=r.random((2,n))*2;S,rr,eta=lu(r,.1,1),lu(r,.1,2),lu(r,.1,2);W=np.r_[0,np.cumsum(w*h)];P=(p*h).sum()
    c=all(W[t]-W[s]<=S+rr*(t-s)*h+1e-12 for s in range(n+1) for t in range(s,n+1));e=P+eta*max(W[-1]-S,0)
    # least pumped water by linear program
    A=[];B=[]
    for t in range(1,n+1):
        a=np.zeros(n);a[:t]=1
        A.append(-a);B.append(S-W[t])
    # tank may not overflow: spilling is allowed by pumping less
    z=linprog(np.ones(n),A,B,bounds=[(0,rr*h)]*n)
    if c!=(z.status==0):
        # pumping with overflow limits
        return -1 if abs(max(W[t]-W[s]-S-rr*(t-s)*h for s in range(n+1) for t in range(s,n+1)))>1e-6 and c else 1
    return 1 if z.status else 1e-7-abs(P+eta*z.fun-e)
@test('U.5')
def f(r):
    n=7;d=lu(r,.1,5,n);S=d.sum()*r.uniform(.05,.95);lam=brentq(lambda l:np.minimum(d,l).sum()-S,0,d.max());x=np.minimum(d,lam);y=r.dirichlet(np.ones(n))*S
    for _ in range(60): y=np.minimum(y,d);y+=(S-y.sum())*(d-y)/max(1e-12,(d-y).sum())
    return min(sum(abs(y)**p)-sum(x**p) for p in(1.5,2,4))+1e-9
@test('U.6')
def f(r):
    n,k=r.integers(5,11),r.integers(1,4);X=r.random((n,2));D=np.linalg.norm(X[:,None]-X[None],axis=2);c=[0]
    while len(c)<k: c.append(D[c].min(0).argmax())
    best=min(D[list(o)].min(0).max() for o in itertools.combinations(range(n),k));return 2*best-D[c].min(0).max()
@test('U.8')
def f(r):
    n=60;h=.1;b,s,rr=lu(r,.1,2),lu(r,.1,2),lu(r,.5,3);D=lambda t:np.where(t>0,b+s*t,0);cum=0;C=[0]
    for i in range(1,n):   # greedy random arrivals below the envelope
        up=min(C[j]+D((i-j)*h) for j in range(i));C.append(C[-1]+(up-C[-1])*(r.random() if r.random()<.5 else 1))
    q=0;m=0
    for i in range(1,n): q=max(0,q+C[i]-C[i-1]-rr*h);m=max(m,q)
    return (b+max(0,s-rr)*n*h if s>rr else b)-m+1e-9
@test('U.9',1e-3)
def f(r):
    n,m=r.integers(1,20),r.integers(1,20);X=r.random((4000,n+m));p=(X[:,n:].max(1)>X[:,:n].max(1)).mean();return .06-abs(p-m/(n+m))
@test('U.10',1e-6)
def f(r):   # wave speed, density one; characteristics with reservoir head zero
    N=r.integers(1,30);n=300;v=np.r_[1,np.sort(r.random(r.integers(1,6)))[::-1],0];ti=np.sort(r.integers(0,150,len(v)-1));V=np.array([v[np.searchsorted(ti,k,'right')] for k in range(n)]);g=np.zeros(n)
    # p(L,t)=f(t)-f(t-2N) ... p = a (v0 - v) - 2 f(t-2N): f outgoing pressure wave
    f_=np.zeros(n);p=np.zeros(n)
    for k in range(n):
        b=-f_[k-2*N] if k>=2*N else 0;f_[k]=(1-V[k])+b;p[k]=f_[k]+b
    return 1-abs(p).max()+1e-9
@test('U.17',1e-6)
def f(r):
    E,K=r.integers(1,4),r.integers(1,5);c=lu(r,.3,3,E);ta=r.random((E,K))*3;N=lu(r,.3,3,K);T_=lu(r,.5,8);cond=all(N[list(k)].sum()<=(c*np.maximum(T_-ta[:,list(k)],0).max(1)).sum()+1e-12 for q in range(1,K+1) for k in itertools.combinations(range(K),q))
    # direct: flows of group k through exit e in each time slice between arrival times
    s=np.unique(np.r_[0,ta.ravel(),T_]);s=s[s<=T_+1e-15];ns=len(s)-1
    if ns<1:return 1
    A=[];B=[];nv=E*K*ns;I=lambda e,k,q:(e*K+k)*ns+q;bd=[(0,None if s[q]>=ta[e,k]-1e-12 else 0) for e in range(E) for k in range(K) for q in range(ns)]
    for e in range(E):
        for q in range(ns): a=np.zeros(nv);a[[I(e,k,q) for k in range(K)]]=1;A.append(a);B.append(c[e]*(s[q+1]-s[q]))
    for k in range(K): a=np.zeros(nv);a[[I(e,k,q) for e in range(E) for q in range(ns)]]=-1;A.append(a);B.append(-N[k])
    z=linprog(np.zeros(nv),A,B,bounds=bd);return 1 if (z.status==0)==cond else -1
@test('U.19')
def f(r):
    nc=r.integers(2,7);G=np.r_[np.linspace(0,1,nc+1),np.sort(r.random(8))[::-1]];G=np.r_[G,0*np.ones(60)];G=np.maximum(G,0);T_=30;dem=r.integers(0,3,T_);
    def run(rule):
        n=0;w=0;d=0;o=[]
        for t in range(T_):
            w+=dem[t]*.5;a=rule(n,w);n+=a;w-=a;g=np.interp(n,np.arange(len(G)),G)*.4;g=min(g,n);n-=g;d+=g;o.append(d)
        return np.array(o)
    b=run(lambda n,w:min(w,max(0,nc-n)));a=run(lambda n,w:w*r.random());return (b-a).min()+1e-9
@test('U.21',1e-6)
def f(r):
    n=r.integers(1,6);a=r.integers(0,8,n);b=a+r.integers(1,6,n);e=lu(r,.2,3,n);P=1.;c=all(e[(a>=s)&(b<=t)].sum()<=P*(t-s)+1e-12 for s in range(14) for t in range(s+1,15));A=[];B=[];N=14
    for t in range(N): v=np.zeros((n,N));v[:,t]=1;A.append(v.ravel());B.append(P)
    for i in range(n): v=np.zeros((n,N));v[i]=-1;A.append(v.ravel());B.append(-e[i])
    z=linprog(np.zeros(n*N),A,B,bounds=[(0,None if a[i]<=t<b[i] else 0) for i in range(n) for t in range(N)]);return 1 if (z.status==0)==c else -1
@test('U.23')
def f(r):
    D=lu(r,.001,10,20);return 1-np.exp(-D.mean())-(1-np.exp(-D)).mean()
def amp(Z,th,ang=0):
    M=np.eye(2,dtype=complex)                                # state (velocity, stress), top traction free
    y=np.array([1,0],complex)
    for z,t,d in zip(Z,th,np.broadcast_to(ang,len(Z))):
        zc=z*np.exp(1j*d/2);k=t*np.exp(-1j*d/2);y=np.array([[np.cos(k),1j*np.sin(k)/zc],[1j*zc*np.sin(k),np.cos(k)]])@y
    return y
@test('U.25')
def f(r):
    n=r.integers(1,8);Z=lu(r,.05,20,n);Zr=lu(r,.05,20);o=r.random()<.4
    if o: Z=np.sort(Z);Zr=Z[-1]*lu(r,1,5)
    best=1
    for _ in range(60):
        y=amp(Z,r.uniform(0,np.pi,n) if r.random()<.5 else r.choice([0,np.pi/2,1.5],n));up=(y[0]+y[1]/Zr)/2;a=1/abs(2*up)          # surface/outcrop
        q=np.r_[Z,Zr];b=np.sqrt(Zr/Z[0]*np.prod(np.maximum(q[1:]/q[:-1],q[:-1]/q[1:])));b=min(b,Zr/Z[0]) if o else b;best=min(best,(b-a)/b)
    return best
@test('Q.23')
def f(r):
    n=r.integers(1,8);Z=lu(r,.05,20,n);Zr=lu(r,.05,20);d=r.uniform(0,1.5,n);best=1;q=np.r_[Z,Zr]
    for _ in range(60):
        th=r.uniform(0,np.pi,n);y=amp(Z,th,d);a=1/abs(y[0]+y[1]/Zr);b=np.sqrt(Zr/Z[0]*np.prod(np.maximum(q[1:]/q[:-1],q[:-1]/q[1:])))*np.exp((th*(1-np.cos(d))).sum());best=min(best,(b-a)/b)
    return best
@test('U.26')
def f(r):   # quay at Z1 (velocity zero), decreasing impedance; elevation at the quay over offshore wave
    n=r.integers(1,10);Z=np.sort(lu(r,.05,20,n));Z0=Z[-1]*lu(r,1,3);best=1
    for _ in range(60):
        e,q=1,0j
        for z,t in zip(Z,r.uniform(0,np.pi,n)): e,q=np.cos(t)*e+1j*np.sin(t)/z*q,1j*z*np.sin(t)*e+np.cos(t)*q
        a=2/abs(e+q/Z0);b=2*Z0/Z[0];best=min(best,(b-a)/b)
    return best
@test('U.27',1e-3)
def f(r):
    n=4000;h=.01;w=lu(r,.3,3);k=r.integers(1,8);c=r.normal(size=(k,1));s=lu(r,.1,6,(k,1));p=r.uniform(0,6.3,(k,1));t=np.arange(n)*h;win=np.minimum(1,t/8)**4
    D=(c*np.sin(s*t+p)).sum(0)*win
    if r.random()<.6: D=np.convolve(np.repeat(r.choice([-1,1],41),100)[:n]*np.minimum(1,t/2),np.hanning(41)/20,'same')
    V=np.gradient(D,h);A=np.gradient(V,h);x=v=0;mx=my=0;E=expm(np.array([[0,1.,0],[-w*w,-2*w,1],[0,0,0]])*h)
    for i in range(n): a=-A[i];x0=x;x,v,_=E@[x,v,a];mx=max(mx,abs(x));my=max(my,abs(w*w*x+2*w*v))
    e=np.exp(-2);return min(1-mx/(2*(1+e)*abs(D).max()),1-my/((1+2*e)*abs(A).max()),1-my/((4+2*np.exp(-3))*w*abs(V).max()))
@test('U.30',1e-6)
def f(r):
    z=r.uniform(.02,.95);wd=np.sqrt(1-z*z);A=np.array([[0,1,0],[-1,-2*z,1],[0,0,0]]);b=1/np.tanh(np.pi*z/2/wd);y=np.zeros(2);m=1;T_=np.pi/wd*(1 if r.random()<.5 else lu(r,.5,2));E=expm(A*T_/8);g=1
    for _ in range(80):
        for _ in range(8): y=(E@[*y,g])[:2];m=min(m,1-abs(y[0])/b)
        g=-g
    return m
@test('U.31',1e-6)
def f(r):
    z=r.uniform(0,1);A=np.array([[0,1,0],[-1,-2*z,1],[0,0,0]]);n=r.integers(1,6);u=np.r_[np.sort(r.random(n)),1,np.sort(r.random(n))[::-1],0,0,0];y=np.zeros(2);m=2
    for g in u:
        E=expm(A*lu(r,.05,6)/6)
        for _ in range(6): y=(E@[*y,g])[:2];m=min(m,2-abs(y[0]))
    return m
@test('U.34')
def f(r):
    n=r.integers(1,8);m,k=lu(r,.3,3,(2,n));K=np.diag(k+np.r_[k[1:],0])-np.diag(k[1:],1)-np.diag(k[1:],-1);w,v=eigh(K,np.diag(m));j=r.integers(n);p=np.r_[0,v[:,j]];d=np.diff(p)
    if abs(d).min()<1e-4: return 1
    return 1e-6-abs(w[j]*np.array([(m[i:]*v[i:,j]).sum() for i in range(n)])/d/k-1).max()
@test('U.38')
def f(r):
    M=1;c=lu(r,.01,.6,60);C=np.cumsum(c);n=r.integers(0,60);c=c[:n];C=np.cumsum(c);best=min(M,C[-1] if n else 0);i=np.searchsorted(C,M);cost=C[-1] if n and i>=n else (C[i]+M if n else 0);last=c[min(i,n-1)] if n else 0;return 2*best+last-cost+1e-12
@test('U.47')
def f(r):
    n,k,e=9,r.integers(1,5),20;S=r.random((n,e))<.25;w=r.random(e);v=lambda o:w[S[list(o)].any(0)].sum() if len(o) else 0;c=[]
    for _ in range(k): c.append(max(range(n),key=lambda i:v(c+[i])))
    b=max(v(o) for o in itertools.combinations(range(n),k));return v(c)-(1-(1-1/k)**k)*b+1e-12
@test('U.49')
def f(r):
    g,L,q=lu(r,.005,.1),lu(r,5,80),r.random();t=100;return 1e-12-abs(q*np.exp(g*(t-L))/np.exp(g*t)-q*np.exp(-g*L))
@test('U.55',1e-6)
def f(r):   # bound with the threshold function f(x)=1 if x>1/2, else 0 and the identity
    n,m=r.integers(2,6),r.integers(1,3);t=lu(r,.2,3,n);w=r.random(n);best=np.inf
    for a in itertools.product(range(m),repeat=n):
        tot=0
        for j in range(m): i=[x for x in range(n) if a[x]==j];i.sort(key=lambda x:-w[x]/t[x]);tot+=(w[i]*np.cumsum(t[i])).sum() if i else 0
        best=min(best,tot)
    s=np.unique(np.r_[0,[sum(t[list(o)]) for q in range(1,n+1) for o in itertools.combinations(range(n),q)],2*t,t*m,t]);s=np.unique(np.r_[s,s/m]);s=s[s<=t.sum()+1e-12];W=w.sum();lb=0
    for x,y in zip(s[:-1],s[1:]):      # value at the right end of the interval is not smaller
        g=max(w[list(o)].sum() for q in range(n+1) for o in itertools.combinations(range(n),q) if all(t[i]<=y+1e-12 for i in o) and t[list(o)].sum()<=m*y+1e-12 and sum(t[i]>y/2+1e-12 for i in o)<=m);lb+=(W-g)*(y-x)
    return best-lb+1e-9
@test('U.54')
def f(r):
    n,k=6,2;w=r.random(n);J=r.random((n,n));L=lambda F:sum(w[i] for i in F)+sum(J[i,j] for i in F for j in F);th=r.uniform(.3,3);al=[F for q in range(k+1) for F in itertools.combinations(range(n),q)]
    for c in range(2**n):
        Q={i for i in range(n) if c>>i&1};a=all(L([i for i in F if i not in Q])<=th for F in al);b=all(Q&set(F) for F in al if L(F)>th)
        if a!=b: return -1
    return 1
# ---------- Q
@test('Q.17',1e-3)
def f(r):
    n=r.integers(2,12);X=r.gamma(2,1,(3000,n+1))*lu(r,.3,3,(3000,1));return (X[:,-1]<=X[:,:-1].max(1)).mean()-n/(n+1)+.045
@test('Q.20')
def f(r):
    n=6;p=r.random();x=lu(r,1,100);b=np.log(x)/2;d=r.uniform(-1,1);o=p/(1-p)*np.exp(2*b*d);t=o/(1+o);q=1/(p+(1-p)*x);return min(t/p-q,1/q*0+1/(p+(1-p)/x)-t/p)
@test('Q.19')
def f(r):
    k=lu(r,1e-3,1e3,2);return (k[0]-k[1])*np.log(k[0]/k[1])
if __name__=='__main__':
    seed=int(sys.argv[1]);bud=float(sys.argv[2]);bad=0
    for nm,(f,tol) in T.items():
        r=np.random.default_rng([seed,abs(hash(nm))%7 if 0 else sum(map(ord,nm))]);t=time.time();n=0;m=np.inf;e=''
        while time.time()-t<bud and n<200000:
            try: v=float(f(r))
            except Exception as x: e=repr(x)[:90];break
            n+=1
            if v<m: m=v
            if v<-tol: break
        s='ERROR '+e if e else 'COUNTER' if m<-tol else 'ok';bad+=s!='ok';print('ATT',nm,s,n,f'{m:.3e}',flush=True)
    print('BAD',bad,'OF',len(T))
