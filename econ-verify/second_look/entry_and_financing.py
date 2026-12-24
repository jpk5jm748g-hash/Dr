from base import *
@chk('11.1 11.2 11.3 11.4','grid search over technology vectors and 60-digit bisection')
def _():
    a,b=90.,1.;c=np.array([15,30,55,70.]);R=np.array([15,20,25,5.]);ka=np.array([1,1,.5,1]);J=[2]
    p0,q0=cour(a,b,c);assert abs(p0-45)<1e-12 and np.allclose(q0,(30,15,0,0));pi0=b*q0**2;eps=np.array([0,0,1,0])
    def Bst(p,a=a,c=c,R=R,ka=ka,pi0=pi0,eps=eps,I=(0,1),J=J):
        best=(1e9,None);n=len(c)
        for S in subs(n):
            if not set(I)|set(J)<=set(S): continue
            D=pi0+eps+ka*(c-p);disc=b*b*ka**2+4*b*D
            if any(disc[i]<0 for i in S): continue
            L=np.maximum(np.maximum(0,p-c),(b*ka+np.sqrt(np.maximum(disc,0)))/2);U=p-c+R;T=a-p
            if any(L[i]>U[i]+1e-12 for i in S) or L[S].sum()>T+1e-12 or U[S].sum()<T-1e-12: continue
            t=L.copy();rem=T-L[S].sum()
            for i in sorted(S,key=lambda i:ka[i]):
                x=min(rem,U[i]-L[i]);t[i]+=x;rem-=x
            co=sum(ka[i]*(c[i]-p+t[i]) for i in S)
            if co<best[0]: r=np.zeros(n);r[S]=(c-p+t)[S];best=(co,r)
        return best
    v,r=Bst(40.);assert abs(v-(-2+.75*389**.5+.25*861**.5))<1e-9 or abs(v-20.128012568)<1e-8
    p,q=cour(a,b,c-r);assert abs(p-40)<1e-9 and (b*q*q-ka*r>=pi0+eps-1e-8).all()
    # witness
    r=np.array([5.5,5.5,19,0]);p,q=cour(a,b,c-r);pr=q*q-ka*r;assert abs(p-40)<1e-12 and np.allclose(pr,(924.75,234.75,6.5,0)) and abs((a-p)**2/2-1250)<1e-9
    # independent: random and refined search never beats the frontier
    rs=0
    for _ in range(12):
        n=3;cc=np.sort(rng.uniform(5,40,n));RR=rng.uniform(2,15,n);kk=rng.uniform(.2,1.5,n);pp0,qq0=cour(60,1,cc);P0=qq0**2;I=[i for i in range(n) if qq0[i]>1e-9]
        r_=rng.uniform(0,1,(60000,n))*RR
        # vectorised equilibrium by bisection
        lo=np.zeros(len(r_));hi=np.full(len(r_),60.)
        for _ in range(50):
            m=(lo+hi)/2;F=m+np.maximum(m[:,None]-cc+r_,0).sum(1)-60;hi=np.where(F>0,m,hi);lo=np.where(F>0,lo,m)
        t=np.maximum(lo[:,None]-cc+r_,0);prof=t*t-kk*r_;ok=(prof>=P0-1e-12).all(1)&(lo<pp0-1e-6);rs+=ok.sum()
        for p,co in zip(lo[ok][:400],(r_*kk).sum(1)[ok][:400]):
            v,_x=Bst(p,60,cc,RR,kk,P0,np.zeros(n),I,[]);assert co>=v-1e-6
    from decimal import Decimal as De,getcontext
    getcontext().prec=60
    A=lambda p:De(235)/2-3*p+((1+(3661-4*p).sqrt())/2+(1+(1021-4*p).sqrt())/2)/2-21
    G=lambda p:90-p-(1+(3661-4*p).sqrt())/2-(1+(1021-4*p).sqrt())/2-(De(1)/2+(De(457)-8*p).sqrt())/2 if 0 else 90-p-(1+(3661-4*p).sqrt())/2-(1+(1021-4*p).sqrt())/2-(1+(457-8*p).sqrt())/4
    def z(f):
        l,h=De('37.5'),De(45);s=f(l)>0
        for _ in range(190):
            m=(l+h)/2
            if (f(m)>0)==s:l=m
            else:h=m
        return l
    pm,pp=z(A),z(G)
    assert De('39.71178579')<pm<De('39.71178580') and De('41.82068953')<pp<De('41.82068954')
    for p in np.linspace(37.6,44.9,400): assert (Bst(p)[0]<=21+1e-9)==(float(pm)-1e-9<=p<=float(pp)+1e-9)
    return f'cost 20.1280125 confirmed, {rs} feasible random technologies never cheaper, price interval [{float(pm):.10f}, {float(pp):.10f}]'
@chk('11.5','random perturbations at the stated radius')
def _():
    for _ in range(4000):
        n=3;a,b=rng.uniform(20,40),rng.uniform(.5,2);d0=rng.uniform(1,18,n);d1=d0-rng.uniform(0,3,n);et=rng.uniform(0,1)
        p0,q0=cour(a,b,d0);p1,q1=cour(a,b,d1);z=et*rng.choice([-1,1,rng.uniform(-1,1)]);P0,Q0=cour(a+z,b,d0+et*rng.choice([-1,1],n));P1,Q1=cour(a+z,b,d1+et*rng.choice([-1,1],n))
        assert abs(P0-p0)<=et+1e-9 and abs(P1-p1)<=et+1e-9 and (abs(b*(Q0-q0))<=2*et+1e-9).all()
        if p0-p1>2*et: assert P0>P1-1e-9
        assert (b*Q1**2-b*Q0**2>=b*q1**2-b*q0**2-4*et/b*(b*q0+b*q1+2*et)-1e-9).all()
    return '4000 perturbed pairs of markets'
@chk('11.7','full Nash test over all entrant sets, concave demand')
def _():
    cnt=0
    for _ in range(400):
        n=4;a=rng.uniform(4,12);b1=rng.uniform(.3,1);b2=rng.uniform(0,.3);P=lambda Q:a-b1*Q-b2*Q*Q;m=lambda Q:b1+2*b2*Q
        Qb=(-b1+math.sqrt(b1*b1+4*b2*a))/(2*b2) if b2>1e-9 else a/b1
        d=rng.uniform(0,a,n);F=rng.uniform(0,4,n)*rng.choice([0,1],n)
        def root(S):
            l,h=0,Qb
            for _ in range(60):
                x=(l+h)/2
                if m(x)*x-sum(max(P(x)-d[i],0) for i in S)>0:h=x
                else:l=x
            return l
        g=lambda i,Q:max(P(Q)-d[i],0)**2/m(Q)
        QS={frozenset(S):root(S) for S in subs(n,True)}
        T={}
        for i in range(n):
            if g(i,0)>=F[i]:
                if g(i,Qb)>=F[i]:T[i]=Qb;continue
                l,h=0,Qb
                for _ in range(60):
                    x=(l+h)/2
                    if g(i,x)>=F[i]:l=x
                    else:h=x
                T[i]=l
        S=frozenset()
        for i in sorted(T,key=lambda i:-T[i]):
            if QS[S|{i}]<=T[i]+1e-9:S=S|{i}
        for i in range(n):
            pay=(g(i,QS[S])-F[i]) if i in S else 0;alt=0 if i in S else g(i,QS[S|{i}])-F[i]
            assert pay>=alt-1e-6
        for A in QS:
            for B in QS:
                if A<=B: assert QS[A]<=QS[B]+1e-9
        cnt+=len(S)
    return f'400 markets, the scanned set is an equilibrium every time ({cnt/400:.2f} entrants on average)'
@chk('11.9 11.10 12.3','dense grids for best replies; support enumeration')
def _():
    def u(r,i,c,rk,a=10,b=1.):
        d=np.array(c,float);d[i]-=r;p,q=cour(a,b,d);return b*q[i]**2-rk*r
    for _ in range(150):
        n=3;a=20;c=rng.uniform(2,18,n);R=rng.uniform(1,8);kk=rng.uniform(.2,8);i=0
        rho=[0,R];pm=cour(a,1,np.r_[1e6,c[1:]])[0]
        if 0<=c[0]-pm<=R: rho.append(c[0]-pm)
        for x in c[1:]:
            rem=a-x-np.maximum(x-c[1:],0).sum();y=c[0]-x+rem
            if rem>=0 and 0<=y<=R: rho.append(y)
        f=lambda r:u(r,0,c,kk,a);assert max(map(f,rho))>=max(map(f,np.linspace(0,R,1501)))-1e-9
    v=[u(r,0,(3,6),4.5) for r in (0,1,2)];assert np.allclose(v,(100/9,23/2,45/4))
    # 11.10
    def pay(x,y): p,q=cour(10,1.,[1-x,6-y]);return q[0]**2-39/8*x,q[1]**2-y/4
    A=[[pay(x,y) for y in (0,2)] for x in (0,1)]
    assert np.allclose([A[1][0][0]-A[0][0][0],A[1][1][0]-A[0][1][0]],(-1/8,65/72)) and np.allclose([A[0][1][1]-A[0][0][1],A[1][1][1]-A[1][0][1]],(.5,-1/18))
    q=Fr(1,8)/(Fr(1,8)+Fr(65,72));p=Fr(1,2)/(Fr(1,2)+Fr(1,18));assert (q,p)==(Fr(9,74),Fr(9,10))
    g=np.linspace(0,2,401);U2=[.9*pay(1,y)[1]+.1*pay(0,y)[1] for y in g];U1=[float(q)*pay(x,2)[0]+(1-float(q))*pay(x,0)[0] for x in np.linspace(0,1,401)]
    assert max(U2)<=max(U2[0],U2[-1])+1e-9 and max(U1)<=max(U1[0],U1[-1])+1e-9
    # 12.3
    def w(x): d=[10-3*x[i]-x[i-1] for i in range(3)];p,q=cour(26,1.,d);return [q[i]**2-18*x[i] for i in range(3)]
    for x in it.product((0,1),repeat=3):
        t=w(x);assert any(w(x[:i]+(1-x[i],)+x[i+1:])[i]>t[i]+1e-9 for i in range(3))
        for i in range(3): assert abs(t[i]-((4+2*x[i]-x[(i+1)%3])**2-18*x[i]))<1e-9
    assert abs(np.mean([w(x)[0] for x in it.product((0,1),repeat=3)])-12.5)<1e-9 and abs(w((0,0,0))[0]-16)<1e-9
    return '150 best replies on 1501-point grids; both no-pure-equilibrium examples exact'
def pot(cons,N):
    d=[0.]*N
    for r in range(N+1):
        ch=False
        for i,j,w in cons:
            if d[i]+w<d[j]-1e-12:d[j]=d[i]+w;ch=True
        if not ch:return d
@chk('11.11 11.13 20.5','balanced-weight dual against the primal LP and extreme points')
def _():
    e=0
    for _ in range(300):
        n=int(rng.integers(3,5));Ss=subs(n);D=rng.integers(-3,5,len(Ss)).astype(float);A=np.array([[1. if i in S else 0 for i in range(n)] for S in Ss])
        pr=lp(np.ones(n),-A,-D,bo=[(None,None)]*n);du=lp(-D,Ae=A.T,be=np.ones(n),bo=[(0,None)]*len(Ss));e=max(e,abs(pr.fun+du.fun));assert (du.x>1e-9).sum()<=n
        eh,m=rng.integers(0,6,n),rng.integers(0,6,n);assert (np.maximum(eh-m,0).sum()<=3)==(lp(np.ones(n),-np.eye(n),(m-eh).astype(float),bo=[(0,None)]*n).fun<=3+1e-9)
        # 20.5 common margin
        v=np.array([rng.uniform(0,len(S)) for S in Ss]);v[-1]=n+1.;b=rng.uniform(0,.5,n);d=rng.uniform(.3,1,n)
        r=lp(np.r_[np.zeros(n),-1],np.vstack([np.c_[-A,np.zeros(len(Ss))],np.c_[-np.eye(n),d]]),np.r_[-v,-b],np.r_[np.ones(n),0][None],[v[-1]],[(None,None)]*(n+1))
        if r.status==0:
            # dual: min v(N)*t - sum lam v - mu b, sum mu d =1, t free
            k=len(Ss);s=lp(np.r_[-v,-b,v[-1]],Ae=np.vstack([np.c_[A.T,np.eye(n),-np.ones(n)],np.r_[np.zeros(k),d,0][None]]),be=np.r_[np.zeros(n),1],bo=[(0,None)]*(k+n)+[(None,None)]);e=max(e,abs(s.fun+r.fun))
    assert e<1e-7;return f'300 games, max gap {e:.1e}, support never above n'
@chk('11.12 12.6','LP over every efficient dominant-strategy charge rule')
def _():
    c=0;e=0
    for n in (2,3,4):
        for k in range(1,n):
            L,H=1.,3.;C=n*L+(k-.5)*(H-L);T=list(it.product((0,1),repeat=n));I={(t,i):a*n+i for a,t in enumerate(T) for i in range(n)};N=len(T)*n
            A=[];r=[]
            for t in T:
                b=sum(t)>=k
                w=np.zeros(N+2);w[N]=-1
                for i in range(n): w[I[t,i]]=-1
                A.append(w);r.append(-C*b)
                for i in range(n):
                    v=H if t[i] else L;w=np.zeros(N+2);w[I[t,i]]=1;w[N+1]=1;A.append(w);r.append(v*b)
                    z=t[:i]+(1-t[i],)+t[i+1:];w=np.zeros(N+2);w[I[t,i]]+=1;w[I[z,i]]-=1;A.append(w);r.append(v*b-v*(sum(z)>=k))
            s=lp(np.r_[np.zeros(N),1,0],np.array(A),r,bo=[(None,None)]*N+[(0,None),(0,0)]);e=max(e,abs(s.fun-(C-n*L)));c+=1
            for add in (0,1.,2.5):
                s=lp(np.r_[np.zeros(N),0,-1],np.array(A),r,bo=[(None,None)]*N+[(0,C-n*L+add),(None,None)]);e=max(e,abs(-s.fun-add/n))
    assert e<1e-7;return f'{c} projects (n up to 4), max error {e:.1e}'
@chk('12.1','perturbed technologies with concave demand')
def _():
    for _ in range(2000):
        n=3;a=rng.uniform(5,10);b1=rng.uniform(.4,1);b2=rng.uniform(0,.2);P=lambda Q:a-b1*Q-b2*Q*Q;m=lambda Q:b1+2*b2*Q;Qb=(-b1+math.sqrt(b1*b1+4*b2*a))/(2*b2) if b2>1e-6 else a/b1
        def root(d):
            l,h=0,Qb
            for _ in range(50):
                x=(l+h)/2
                if m(x)*x-np.maximum(P(x)-d,0).sum()>0:h=x
                else:l=x
            return l
        d=rng.uniform(0,a,n);d2=np.maximum(d+rng.normal(0,.3,n),0);Q,Q2=root(d),root(d2);D=abs(d-d2).sum();m0=b1;Mx=m(Qb);Hh=2*b2
        assert abs(Q-Q2)<=D/m0+1e-9
        g=lambda d,Q:np.maximum(P(Q)-d,0)**2/m(Q);assert (abs(g(d,Q)-g(d2,Q2))<=2*a/m0*(Mx*D/m0+abs(d-d2))+a*a*Hh/m0**3*D+1e-9).all()
    return '2000 pairs of technology profiles'
@chk('12.2','potential identity, contraction and iteration')
def _():
    e=0;k=0
    for _ in range(400):
        n=3;b=1.;w=rng.uniform(.5,2,n);S=rng.uniform(-.2,.3,(n,n));S=(S+S.T)/2;Dii=rng.uniform(.3,.6,n);D=np.array([[Dii[i] if i==j else S[i,j]/(w[i]*Dii[i]) for j in range(n)] for i in range(n)])
        M=rng.uniform(1,3,n);kap=rng.uniform(1.5,5,n);K=lambda x:kap*x*x/2;A=np.diag(w*Dii)@D;assert abs(A-A.T).max()<1e-12
        Ph=lambda x:2/b*(w*Dii*M*x).sum()+x@A@x/b-(w*K(x)).sum();u=lambda x:(M+D@x)**2/b-K(x)
        x=rng.uniform(0,1,n);
        for i in range(n):
            # own part is quadratic: potential difference equals weighted payoff difference
            y=x.copy();y[i]=rng.uniform(0,1);e=max(e,abs(Ph(y)-Ph(x)-w[i]*(u(y)[i]-u(x)[i])))
        mu=kap-2*Dii**2/b;Lc=(2*Dii*(abs(D).sum(1)-Dii)/(b*mu)).max()
        if mu.min()>0 and Lc<1:
            BR=lambda x:np.clip(2*Dii*(M+D@x-Dii*x)/(b*kap-2*Dii**2),0,1);x0=rng.uniform(0,1,n);x1=BR(x0);s=np.ones(n)
            for _ in range(3000): s=BR(s)
            z=x0
            for j in range(1,12): z=BR(z);assert abs(z-s).max()<=Lc**j*abs(x1-x0).max()/(1-Lc)+1e-12
            k+=1
    assert e<1e-9;return f'potential identity error {e:.1e}, {k} contractive games'
@chk('12.4 12.5','charge LP against multiplier LP written separately; best rule by enumeration')
def _():
    e=0;neg=0;feas=0
    for _ in range(250):
        n=2;T=list(it.product((0,1),repeat=n));W=len(T)*n;I=lambda t,i:T.index(t)*n+i
        val=np.sort(rng.uniform(0,4,(n,2)),1);C=rng.uniform(1,6);f={t:int(rng.random()<.6) for t in T}
        ed=[];
        for t in T:
            for i in range(n):
                z=t[:i]+(1-t[i],)+t[i+1:];ed.append((I(z,i),I(t,i),val[i][t[i]]*(f[t]-f[z])))   # p_t - p_z <= v(f_t-f_z)
        cyc=any(a+b<-1e-12 for (i,j,a) in ed for (k,l,b) in ed if (i,j)==(l,k))
        U={(S,t):sum(val[i][t[i]] for i in S)*f[t]-(rng.uniform(0,.5) if len(S)>1 else 0) for S in ((0,),(1,),(0,1)) for t in T}
        A=[];r=[]
        for i,j,w in ed: v=np.zeros(W+1);v[j]+=1;v[i]-=1;A.append(v);r.append(w)
        for (S,t),x in U.items(): v=np.zeros(W+1);v[[I(t,i) for i in S]]=1;A.append(v);r.append(x)
        for t in T: v=np.zeros(W+1);v[[I(t,i) for i in range(n)]]=-1;v[W]=-1;A.append(v);r.append(-C*f[t])
        A=np.array(A);r=np.array(r);P=lp(np.r_[np.zeros(W),1],A,r,bo=[(None,None)]*W+[(0,None)])
        assert (P.status==0)==(not cyc)
        if cyc: neg+=1;continue
        feas+=1
        ne,nu,nt=len(ed),len(U),len(T);c=-r;Ae=A[:,:W].T;Du=lp(-c,A_:=np.r_[np.zeros(ne+nu),np.ones(nt)][None],[1.],Ae,np.zeros(W),[(0,None)]*len(r));e=max(e,abs(-Du.fun-P.fun))
        # 12.5
        Rb=P.fun+rng.uniform(0,2);H=[val[i][t[i]]*f[t] for t in T for i in range(n)]
        A2=np.vstack([np.c_[A[:,:W],np.zeros(len(r))],np.c_[np.eye(W),np.ones(W)]]);r2=np.r_[r,H];r2[ne+nu:ne+nu+nt]+=Rb
        s=lp(np.r_[np.zeros(W),-1],A2,r2,bo=[(None,None)]*(W+1));Du=lp(r2,Ae=A2.T,be=np.r_[np.zeros(W),1],bo=[(0,None)]*len(r2));e=max(e,abs(s.fun+Du.fun))
        assert Du.x[ne+nu:ne+nu+nt].sum()*n>=1-1e-7
    assert e<1e-7;return f'{feas} implementable and {neg} cyclic rules, max duality gap {e:.1e}'
@chk('11.8','entry condition against the entrant profit computed directly')
def _():
    y=n_=0
    for _ in range(4000):
        a=rng.uniform(4,12);b1=rng.uniform(.3,1);b2=rng.uniform(0,.3);P=lambda Q:a-b1*Q-b2*Q*Q;m=lambda Q:b1+2*b2*Q;Qb=(-b1+math.sqrt(b1*b1+4*b2*a))/(2*b2) if b2>1e-6 else a/b1
        k=int(rng.integers(1,4));Q=rng.uniform(.05,.95)*Qb;p=P(Q);t=rng.dirichlet(np.ones(k))*m(Q)*Q;d=p-t;cj=rng.uniform(0,a);Fj=rng.uniform(0,3)
        def root(dd):
            l,h=0,Qb
            for _ in range(60):
                x=(l+h)/2
                if m(x)*x-np.maximum(P(x)-dd,0).sum()>0:h=x
                else:l=x
            return l
        g=lambda q:max(P(q)-cj,0)**2/m(q);Qn=root(np.r_[d,cj]);prof=g(Qn)-Fj
        if g(0)<=Fj: ok=True
        else:
            l,h=0,Qb
            for _ in range(60):
                x=(l+h)/2
                if g(x)<=Fj:h=x
                else:l=x
            Qj=h;Pj=P(Qj);lhs=np.maximum(t+Pj-p,0).sum();rhs=m(Qj)*Qj-max(Pj-cj,0);ok=lhs>=rhs
            K=max(sum(t[i]+Pj-p for i in S) for S in subs(k,True));assert abs(K-lhs)<1e-9
        if abs(prof)>1e-6: assert ok==(prof<=0);y+=ok;n_+=not ok
    return f'{y} protected and {n_} contestable cases, no disagreement'
save('results_entry_and_financing')
