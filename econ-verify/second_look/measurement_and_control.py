from base import *
from scipy.stats import norm
from scipy.integrate import quad,dblquad
from scipy.optimize import brentq
@chk('27.13','quadrature of both terms, root, and random covariances by simulation')
def _():
    D=lambda s,x:s*norm.pdf(x/s)-x*norm.sf(x/s)
    J=lambda s,a:3*s/math.pi*quad(lambda t:math.cos(t)*quad(lambda r:math.exp(-r*r/2),0,a/(s*math.cos(t)))[0],0,math.pi/3)[0]
    W=lambda s,m=.5:.5-J(s,m+1)-D(s,m+.5);r=brentq(W,.3,.7,xtol=1e-14);assert .47961710916<r<.47961710920
    # simulated extreme law: three planar vectors at 120 degrees
    G=rng.normal(size=(2000000,2));v=np.array([[1,0],[-.5,.75**.5],[-.5,-.75**.5]]);s=.45;M=(G@v.T*s).max(1);x=np.maximum(1.5-M,0).mean();y=np.maximum(1+s*G[:,0],0).mean();assert abs((x-y)-W(s))<3e-3
    worst=9
    for _ in range(60):
        Q=rng.normal(size=(3,3));C=Q@Q.T;C/=C.diagonal().max();L=np.linalg.cholesky(C+1e-12*np.eye(3));Z=rng.normal(size=(100000,3))@L.T*s;a=np.maximum(1.5+Z.min(1),0).mean();b=1+D(s,1.);worst=min(worst,a-b-W(s))
    assert worst>-6e-3
    for d in np.linspace(0,2,201):
        a,b=1.5,1.;assert ((max(a-d,0)-(b+d))>1e-12)==(d<.25-1e-12)
    return f'sigma*/A = {r:.11f}'
@chk('28.3 37.3 37.4','random rank-deficient records; phase solves')
def _():
    e=0
    for _ in range(200):
        n,m,T=2,1,2;Z=rng.normal(size=(3,2))@rng.normal(size=(2,6));Th=rng.normal(size=(2,3));eps=.5;Er=rng.normal(size=(2,6));Er*=.3*eps/np.linalg.norm(Er,2);X=Th@Z+Er;Zp=np.linalg.pinv(Z,rcond=1e-10);T_=X@Zp;Rr=X@(np.eye(6)-Zp@Z);D=eps**2*np.eye(2)-Rr@Rr.T;assert np.linalg.eigvalsh(D).min()>0
        h=rng.normal(size=2);v=rng.normal(size=6);d=Z@v;v=Zp@d;rad=math.sqrt(h@D@h)*np.linalg.norm(v);De=np.outer(D@h,v)/math.sqrt(h@D@h)/np.linalg.norm(v)@Zp
        for s in (1,-1):
            A=T_+s*De;assert np.linalg.norm(X-A@Z,2)<=eps+1e-9;e=max(e,abs(h@A@d-(h@T_@d+s*rad)))
        for _ in range(20):
            B=rng.normal(size=(2,3));B=B@Z@Zp;l=0;hi=10.
            for _ in range(40):
                mid=(l+hi)/2
                if np.linalg.norm(X-(T_+mid*B)@Z,2)<=eps:l=mid
                else:hi=mid
            assert abs(h@(l*B)@d)<=rad+1e-9
        # phasor
        F=Th[:,:2]*.3;Gm=Th[:,2:];z=np.exp(1j*rng.uniform(0,6));x=np.linalg.solve(z*np.eye(2)-F,Gm[:,0]);w=np.linalg.svd(Z)[0][:,2];d1=rng.normal(size=2);A2=np.c_[F,Gm]+.1*np.outer(d1,w);y=np.linalg.solve(z*np.eye(2)-A2[:,:2],A2[:,2]);inn=abs(w@np.r_[x,1])<1e-9;assert (abs(x-y).max()>1e-9)==(not inn)
    k=np.arange(4000);
    for ph in rng.uniform(0,6.28,100):
        f1,f2=2*np.pi/12*1,None
        # the pair: quarterly frequencies with equal annual aliases 2pi/3 : pi/6 and 2pi/3
        a=np.cos(np.pi/6*4*k+ph);b=np.cos(2*np.pi/3*4*k+ph);assert abs(a-b).max()<1e-8
        d=[abs(math.cos(np.pi/6*q+ph)-math.cos(2*np.pi/3*q+ph)) for q in (1,5)];assert max(d)>1e-3
    for q in (1,2,3,5,6,7):
        ph=-(2*np.pi/3+np.pi/6)*q/2;assert abs(math.cos(np.pi/6*q+ph)-math.cos(2*np.pi/3*q+ph))<1e-12
    assert e<1e-9;return f'200 records, endpoint error {e:.1e}; the alias pair is separated by quarters 1 and 5 and by no single quarter'
@chk('29.1 29.2 29.3','exact arithmetic and all orders')
def _():
    for _ in range(1000):
        M,p=Fr(int(rng.integers(1,50))),Fr(int(rng.integers(1,50)),7);q=M/(2*p)
        for k in range(0,41):
            x=q*k/20;assert 2*p*x-p*x*x/(2*q)-p*x<=2*p*q-p*q/2-p*q and p*x-p*x*x/(2*q)<=p*q-p*q/2
        assert p*q==M/2<=M
    for N in range(1,7):
        alt=[1 if i%2==0 else -1 for i in range(2*N)];grp=[1]*N+[-1]*N
        def need(o):
            a=b=x=0
            for s in o:x+=s;a=max(a,x);b=max(b,-x)
            return a+b
        assert (need(alt),need(grp))==(1,N) and min(need(o) for o in set(it.permutations(alt)) ) ==1 if N<5 else need(alt)==1
    return '1000 price constructions; both timing orders'
@chk('30.2 31.5 36.4','LP over all completions')
def _():
    e=0;S3=[frozenset(i for i in range(3) if m>>i&1) for m in range(8)];sg=np.array([(-1)**(3-len(s)) for s in S3],float)
    A=[];
    for a,s in enumerate(S3):
        for b,t in enumerate(S3):
            if s<t:v=np.zeros(8);v[a]=1;v[b]=-1;A.append(v)
    A=np.array(A)
    ups=[m for m in range(256) if all((m>>b&1) or not(m>>a&1) for a in range(8) for b in range(8) if S3[a]<S3[b])]
    for _ in range(300):
        U=10.;tr=rng.uniform(0,10,8);tr=np.array([max(tr[b] for b in range(8) if S3[b]<=S3[a]) for a in range(8)]);O=[a for a in range(8) if rng.random()<.6]
        bo=[(tr[a],tr[a]) if a in O else (0,U) for a in range(8)];lo=lp(sg,A,np.zeros(len(A)),bo=bo).fun;hi=-lp(-sg,A,np.zeros(len(A)),bo=bo).fun
        lv=sorted({0,U}|{tr[a] for a in O});L=H=0
        for x,y in zip(lv,lv[1:]):
            v=(x+y)/2;W=[sum(sg[a] for a in range(8) if m>>a&1) for m in ups if all((m>>a&1)==(tr[a]>=v) for a in O)];L+=(y-x)*min(W);H+=(y-x)*max(W)
        # thresholds measured above the common lower bound, whose contrast is zero
        e=max(e,abs(L-lo),abs(H-hi))
        # 36.4
        b=rng.uniform(0,2,8)*(rng.random(8)<.8);Y=np.array([sum(b[k] for k in range(8) if S3[k]<=S3[a]) for a in range(8)])
        ab=[[(0,b[k]) if i in S3[k] else (b[k],0) for i in range(3)] for k in range(8)]
        for a in range(8): e=max(e,abs(Y[a]-sum(min(ab[k][i][0]+ab[k][i][1]*(i in S3[a]) for i in range(3)) if S3[k] else b[k] for k in range(8))))
        # 31.5 greedy
        n=6;w=rng.dirichlet(np.ones(n));u=rng.dirichlet(np.ones(n));h=-lp(-u,Ae=w[None],be=[.759],bo=[(0,1)]*n).fun;r=.759;v=0
        for i in np.argsort(-u/w):x=min(r,w[i]);v+=u[i]/w[i]*x;r-=x
        e=max(e,abs(v-h));l=lp(u,Ae=w[None],be=[.759],bo=[(0,1)]*n).fun;assert l<=.759+1e-9
        l=lp(np.eye(n)[0],Ae=w[None],be=[.759],bo=[(0,1)]*n).fun;e=max(e,abs(l-max(0,1-.241/w[0])))
    mu=(10,11,12,10.5,13,11.8,12.7,13);assert mu[7]-mu[4]-mu[5]-mu[6]+mu[1]+mu[2]+mu[3]-mu[0]==-1
    assert e<1e-7;return f'300 tables, max error {e:.1e}'
@chk('35.7 35.8','spending LP')
def _():
    e=0
    for _ in range(300):
        T,m=4,2;lam=rng.uniform(0,1,m);th=rng.uniform(.3,1,m);r=np.sort(rng.uniform(0,1,T));N=m*T
        # states x_it = lam x_{i,t-1} + th_i s_it ; need x_it>=r_t for all i; per-year cap F
        A=[];b=[]
        for i in range(m):
            for t in range(T):
                v=np.zeros(N+1)
                for k in range(t+1):v[i*T+k]=-th[i]*lam[i]**(t-k)
                A.append(v);b.append(-r[t])
        for t in range(T):v=np.zeros(N+1);v[[i*T+t for i in range(m)]]=1;v[N]=-1;A.append(v);b.append(0)
        p=lp(np.r_[np.zeros(N),1],np.array(A),b,bo=[(0,None)]*(N+1)).fun
        # dual: max sum z r, w_k >= theta_i sum_{t>=k} z_it lam^(t-k), sum w =1
        M=[]
        for i in range(m):
            for k in range(T):
                v=np.zeros(N+T);v[N+k]=-1
                for t in range(k,T):v[i*T+t]=th[i]*lam[i]**(t-k)
                M.append(v)
        q=-lp(-np.r_[np.tile(r,m),np.zeros(T)],np.array(M),np.zeros(N),np.r_[np.zeros(N),np.ones(T)][None],[1.],[(0,None)]*(N+T)).fun;e=max(e,abs(p-q))
        l=rng.uniform(.05,1);h=rng.uniform(.1,1);r=np.sort(rng.uniform(0,1.5,5));a=[0]*5;a[4]=r[4]
        for t in range(3,-1,-1):a[t]=max(r[t],(a[t+1]-h)/l)
        L=np.array([[l**(t-k) if k<=t else 0 for k in range(5)] for t in range(5)]);s=lp(np.ones(5),-L,-r,bo=[(0,h)]*5)
        assert (s.status==0)==(a[0]<=h+1e-9)
        if s.status==0:e=max(e,abs(s.fun-(a[4]+(1-l)*sum(a[:4]))))
    g=np.array([2.83012,2.25508,2.13899,1.90392,1.8871059723]);r=np.log((1+np.array([4,6,8,10,12])/100)/(1+g/100))
    assert e<1e-7;return f'300 programs, max error {e:.1e}'
@chk('38.5','simulated joint quantiles with singular covariance')
def _():
    for _ in range(20):
        Q=rng.normal(size=(5,2));Q/=np.linalg.norm(Q,axis=1)[:,None];Z=(rng.normal(size=(400000,2))@Q.T).max(1);k=np.quantile(Z,.95);assert k<=norm.ppf(1-.05/5)+.01 and abs((rng.normal(size=(400000,2))@Q.T<=k).all(1).mean()-.95)<2e-3
    return '20 rank-two covariances'
@chk('40.5 40.6','all simple cycles of the 27-edge graph in integers')
def _():
    r={'LDK':1356080,'KDL':77280,'KLD':1249820,'LKD':877680};S=[a+b for a in 'DKL' for b in 'DKL'];E=[(a,b) for a in range(9) for b in range(9) if S[a][1]==S[b][0]];C=[]
    adj={a:[b for x,b in E if x==a] for a in range(9)}
    def dfs(s,v,p):
        for w in adj[v]:
            if w==s:C.append(tuple(p))
            elif w>s and w not in p:dfs(s,w,p+[w])
    for s in range(9):dfs(s,s,[s])
    lab=lambda c:[S[c[i]]+S[c[(i+1)%len(c)]][1] for i in range(len(c))]
    cs=[(len(c),lab(c)) for c in C];st=next(l for n,l in cs if n==3 and set(l)=={'LDK','DKL','KLD'});m0=Fr(1356080+1249820,3)
    rad=min((m0-Fr(sum(r.get(x,0) for x in l),n))/(2*(1-Fr(len(set(l)&set(st)),n))) for n,l in cs if set(l)!=set(st)) # sharp: worst perturbation -e on st, +e elsewhere
    assert rad==Fr(651475,3)
    # nonnegative rewards on four edges only: minimise over competitors
    f=lambda a,b,c,d:max(Fr(a+b,3),Fr(c+d,3),Fr(a+d,4));best=f(1356080,1249820,877680,77280);e=412735
    assert f(1356080-e,1249820-e,877680+e,77280+e)==Fr(1356080+1249820-2*e,3)
    for g in (e-1,e+1):assert (f(1356080-g,1249820-g,877680+g,77280+g)==Fr(1356080+1249820-2*g,3))==(g<e+.5)
    for _ in range(300):
        a,b,c,d=[int(x) for x in rng.integers(0,100,4)];q={'LDK':a,'KLD':b,'LKD':c,'KDL':d};assert max(Fr(sum(q.get(x,0) for x in l),n) for n,l in cs)==f(a,b,c,d)
    return f'{len(cs)} simple cycles; radius 651475/3 and 412735 in units of 1/1122000000'
@chk('41.1 41.2 41.3 41.4 41.5 41.7','spectral evolution, simulated packets and finite clocks')
def _():
    N=64;g=np.arange(N)*2*np.pi/N;kk=np.fft.fftfreq(N,1/N)
    for _ in range(40):
        D=rng.uniform(.2,1);om=rng.uniform(0,3);p=rng.uniform(0,1,(2,N));p=np.array([np.fft.ifft(np.fft.fft(x)*np.exp(-.05*kk**2)).real for x in p]);p/=p.sum()/N;u=abs(rng.normal()+rng.normal()*np.cos(g)+rng.normal()*np.sin(3*g));tot=p.sum(0)
        T=4.;ts=np.linspace(0,T,801);J=[]
        for t in ts:J.append((np.fft.ifft(np.fft.fft(tot)*np.exp(-(D*kk**2+1j*om*kk)*t)).real*u).mean())
        J=np.array(J);assert (J>=u.min()-1e-9).all() and (J<=u.max()+1e-9).all()
        lhs=abs(np.trapezoid(J,ts)/T-u.mean());assert lhs<=(1-math.exp(-D*T))/(D*T)*math.sqrt(((u-u.mean())**2).mean())*math.sqrt(((tot-1)**2).mean())+1e-4
    for _ in range(500):
        n=int(rng.integers(1,30));L=rng.uniform(1,5);z=(np.arange(n)/n*L+rng.uniform(0,L))%L;a=rng.uniform(0,40);assert abs(np.floor((z+a)/L).mean()-a/L)<=1/n+1e-9
        m=rng.uniform(0,1,n);aj=rng.uniform(0,40,n);assert abs((m*(np.floor((z+aj)/L)-aj/L)).sum())<=m.sum()
    # stationary diffusing phase
    R=4000;dt=.01;th=rng.uniform(0,2*np.pi,R);D=.5;A=np.zeros(R);u=lambda x:1+np.cos(x);T=40
    for _ in range(int(T/dt)):A+=u(th)*dt;th+=math.sqrt(2*D*dt)*rng.normal(size=R)
    s2=.5;assert abs((A/T).mean()-1)<.02 and A.var()<=2*s2*T/D*1.05
    for L in (10,20,30):assert (A<L).mean()<=2*s2*T/(D*(T-L)**2)+.01
    for N in (2,3,5,8,16):
        for al in (.3,1):
            P1=(np.roll(np.eye(N),1,1)+np.roll(np.eye(N),-1,1))/2;I=np.eye(N);P=(1-al)*np.eye(N**3 if N<9 else 1) if N<6 else None
            if N<6:
                P=P+al/3*(np.kron(np.kron(P1,I),I)+np.kron(np.kron(I,P1),I)+np.kron(np.kron(I,I),P1));ev=np.sort(np.linalg.eigvalsh(P));f=np.sort([1-al/3*sum(1-math.cos(2*np.pi*k/N) for k in q) for q in it.product(range(N),repeat=3)]);assert abs(ev-f).max()<1e-10
    for n in it.product((1,2,3,4,5),repeat=3):
        for w in ((1,1,1),(1,2,1),(2,3,1)):
            H=math.lcm(*[a//math.gcd(a,b) for a,b in zip(n,w)]);orb={tuple(t*b%a for a,b in zip(n,w)) for t in range(H)};full=len(orb)==n[0]*n[1]*n[2];assert len(orb)==H
            cop=all(math.gcd(n[i],n[j])==1 for i in range(3) for j in range(i)) and all(math.gcd(a,b)==1 for a,b in zip(n,w));assert full==cop
    return '40 spectral runs, 500 packet sets, 4000 diffusing phases, 375 clock triples'
@chk('41.6','slot permutations on small ledgers')
def _():
    for _ in range(500):
        n=3;M=int(rng.integers(1,8));sl=[int(x) for x in rng.integers(0,n,M)];own=[[i for i in range(M) if sl[i]==k] for k in range(n)];st=[len(x) for x in own];pay=[]
        for _ in range(8):
            i,j=rng.integers(0,n,2)
            if i!=j and own[i]:q=int(rng.integers(1,len(own[i])+1));mv=own[i][:q];own[i]=own[i][q:];own[j]=own[j]+mv;pay.append((i,j,q))
        for i,j,q in pay[::-1]:mv=own[j][-q:] if q else [];own[j]=own[j][:-q];own[i]=own[i]+mv
        assert [len(x) for x in own]==st;pos=[x for o in own for x in o];ini=[i for k in range(n) for i in range(M) if sl[i]==k];pm=dict(zip(ini,pos));seen=set();tot=0
        for s in range(M):
            if s not in seen:
                x=s;l=0
                while x not in seen:seen.add(x);x=pm[x];l+=1
                tot+=l
        assert tot==M
    return '500 repeated batches, total winding equals the money stock'
@chk('42.5','bisection with the archived baseline')
def _():
    g=[Fr(x) for x in ('2.83012','2.25508','2.13899','1.90392','1.8871059723')];t=[4,6,8,10,12];B=[Fr(100)]
    for x in g:B.append(B[-1]*(1+x/100))
    def d(dl):
        z=Fr(0)
        for k in range(5):z=(1+dl)/(1-dl)*((1+Fr(t[k],100))*(B[k]+z)-B[k+1])
        return z
    T=Fr(300*729*3961980,1000*17801080);a,b=Fr(6673091664487,10**14),Fr(6673091664488,10**14);assert d(a)<T<d(b);z0=d(Fr(0))*1000*17801080/(729*3961980);assert 216<z0<217
    r={'LDK':1356080,'KDL':77280,'KLD':1249820,'LKD':877680};V=max(sum(r.get(''.join(w[i:i+3]),0) for i in range(4)) for w in it.product('DKL',repeat=6));assert V==3961980
    return f'bracket confirmed exactly; least stock at zero error {float(z0):.6f}'
@chk('43.2 45.10','step controls against the enclosure; worst histories')
def _():
    w=0
    for _ in range(300):
        n=240;c=int(rng.integers(1,6))*4;u=(rng.random(n)<rng.random()).astype(float);l=n//c;P=np.repeat(u.reshape(c,l).mean(1),l);X=np.r_[0,np.cumsum(u-P)]/n;assert abs(X).max()<=1/c/4+1e-12
        s=rng.uniform(.1,.6);k=lambda t:np.exp(-t*t/2/s/s);t=np.arange(n)/n
        z=max(abs(((u-P)[:i]*k((i-.5-np.arange(i))/n)).sum()/n) for i in range(20,n+1,20));assert z<=(1/c)/4*(2*k(0)-k(1.))+2e-2/n+1e-3;w=max(w,z*c*4/(2*k(0)-k(1.)))
        kk=rng.normal(size=12)*.7**np.arange(12);M=5;A=2.;a=A*np.sign(kk);assert abs((kk[M:]*a[M:]).sum()-A*abs(kk[M:]).sum())<1e-12
        kk=abs(kk);bt=kk.sum();tau=kk[M:].sum()/bt;a=rng.uniform(0,A,12);assert 0<=(kk[M:]*a[M:]).sum()/bt<=A*tau+1e-12
    u=np.r_[np.ones(120),np.zeros(120)];assert abs(max(abs(np.cumsum(u-.5)/240))-.25)<1e-9 and sum(12.5**n/math.factorial(n) for n in range(9))>20000 and Fr(69197477309,2064384)==sum(Fr(25,2)**n/math.factorial(n) for n in range(9))
    return f'300 controls, largest share of the bound used {w:.2f}'
@chk('44.3 44.10 44.12','direct formulas on random households, menus and moment tests')
def _():
    for _ in range(300):
        H=2;k=rng.uniform(1,4,H);K=k.sum();lam=rng.uniform(.1,.6,H);bs=rng.uniform(0,.9,H);om=rng.dirichlet(np.ones(H));y=rng.uniform(3,6,H)
        # G(T) = T + bonds - fixed; interior labour branch: nonleisure outlay a(I), rent r from 2Kr = sum J + T - M
        a=1-lam;I0=y;Ts=np.linspace(0,.8*(y/np.maximum(om,1e-9)).min(),40)
        r=np.array([((a*(I0-om*T)).sum()+T)/(2*K-(a*k).sum()) for T in Ts]);G=[T+(bs*a*(I0-om*T+r_*k)).sum() for T,r_ in zip(Ts,r)];sl=np.diff(G)/np.diff(Ts);dr=(1-(a*om).sum())/(2*K-(a*k).sum());assert np.allclose(sl,((1-bs*a)*om).sum()+dr*(bs*a*k).sum()) and sl.min()>=0
    c=0
    for _ in range(600):   # finite menu with quasilinear utility: receipt interval by scanning
        Q=[(i,j) for i in range(3) for j in range(3)];v={q:rng.uniform(0,6)*(sum(q)>0) for q in Q};p=rng.uniform(.2,2,2);q=Q[int(rng.integers(9))];a=rng.uniform(-2,4);U0=rng.uniform(0,4);x=lambda z:p@np.array(z)
        lo=max(0,U0-v[q])-a;up=min([x(z)-x(q)-a for z in Q if v[z]-v[q]>x(z)-x(q)+1e-12],default=1e9)
        for t in rng.uniform(-6,8,30):
            m=a+t;ok=m>=0 and v[q]+m>=U0 and all(v[z]+m+x(q)-x(z)<=v[q]+m+1e-12 for z in Q if m+x(q)-x(z)>=0)
            assert ok==(t>=lo and t<up);c+=1
    # moments: linear map closes means, squaring does not
    a=np.array([0.,2.,1.,1.]);b=np.array([1.,1.,1.,1.]);assert a.mean()==b.mean() and (a**2).mean()!=(b**2).mean() and (3*a+1).mean()==(3*b+1).mean()
    for _ in range(200): # finite spaces: rank test against a signed annihilator
        n=5;f=np.c_[np.ones(n),rng.integers(0,3,(n,2))];M=rng.integers(0,n,n);g=f[M];ins=np.linalg.matrix_rank(np.c_[f,g])==np.linalg.matrix_rank(f);u,s,vt=np.linalg.svd(f.T);null=vt[np.linalg.matrix_rank(f):];assert ins==bool(abs(null@g).max()<1e-9 if len(null) else True)
    return f'300 tax lines, {c} receipts, 200 finite maps'
@chk('45.9','finite truncations of a public-history chain')
def _():
    # single owner, s0=1, s1=-1, cap 1: every prefix feasible with the cap kept, infeasible with forced liquidation
    def feas(T,liq):
        A=[];n=2*(T+1);Ae=np.zeros((T+1,n));be=[1,-1]+[0]*(T-1);be=be[:T+1]
        for t in range(T+1):
            Ae[t,2*t]=1;Ae[t,2*t+1]=1   # payout + holding
            if t:Ae[t,2*t-1]=-1
        bo=[(0,None),(0,1)]*(T+1)
        if liq:bo[-1]=(0,0)
        return lp(np.zeros(n),Ae=Ae,be=be,bo=bo).status==0
    assert all(feas(T,False) for T in range(0,12)) and feas(0,True)
    # random infinite periodic chains: all prefixes feasible iff the greatest fixed point contains the start
    k=0
    for _ in range(400):
        per=int(rng.integers(1,4));s=rng.integers(-2,3,per);H=int(rng.integers(0,4));fl=rng.integers(0,2,per);T=30
        need=0
        for t in range(T-1,-1,-1):need=max(0,need+fl[t%per]-s[t%per]) if need<=H else 99
        ok1=need<=0
        h=0;ok2=True
        for t in range(300):
            h=h+s[t%per]-fl[t%per]
            if h<0:ok2=False;break
            h=min(h,H)
        assert ok1==ok2,(per,s,H,fl);k+=ok1
    return f'400 periodic chains, {k} sustainable; prefix test and infinite simulation agree'
@chk('56.1','LP on the three-block table')
def _():
    e=0
    for _ in range(300):
        n=5;A=rng.uniform(0,.18,(n,n));nu=rng.uniform(.2,.6,n);mu=nu@np.linalg.inv(np.eye(n)-A);f0=rng.uniform(1,5,n);Y=mu@f0;t=.12;e=max(e,abs(lp(np.ones(n),-mu[None],[-t*Y],bo=[(0,None)]*n).fun-t*Y/mu.max()),abs(mu@(f0*t)-t*Y))
    V=2538.87;m=.948;assert abs(.12*V-304.7)<.05
    return f'300 tables, max error {e:.1e}'
@chk('50.7','iteration rounded down')
def _():
    import decimal as d
    k,r=15.,35.;m=99
    for j in range(1,11):
        s=math.floor(math.sqrt(k)*1e9)/1e9;k,r=math.floor((.75*k+1.3*s)*1e9)/1e9,math.floor((.9*r+.65*s)*1e9)/1e9;m=min(m,r)
    assert m>30 and k>23.47 and r>31.23 and .75*k+1.3*math.sqrt(k)>k and .9*r+.65*math.sqrt(k)>=r
    return f'k10 = {k:.4f}, r10 = {r:.4f}, least reserve {m:.4f}; margins covered by the interval program of Chapter 58'
save('results_measurement_and_control')
