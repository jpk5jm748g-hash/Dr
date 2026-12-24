from base import *
@chk('13.1 13.2','LP for the largest margin over all gain schedules')
def _():
    e=0;pos=neg=0
    for _ in range(200):
        n=int(rng.integers(2,5));Sx=subs(n,True);idx={tuple(A):a for a,A in enumerate(Sx)};S=[rng.uniform(-.5,3)*max(len(A),.5) for A in Sx];S[0]=abs(S[0])*rng.choice([0,1]);S=np.array(S);g=rng.dirichlet(np.ones(n))*S[-1] if S[-1]>0 else np.full(n,S[-1]/n)
        N=n*len(Sx);A=[];r=[];Ae=[];b=[]
        for a,B in enumerate(Sx):
            v=np.zeros(N+1);v[a*n:a*n+n]=1;Ae.append(v);b.append(S[a])
            for i in range(n):
                if i not in B:
                    c=idx[tuple(sorted(B+[i]))];v=np.zeros(N+1);v[a*n+i]=1;v[c*n+i]=-1;v[N]=1;A.append(v);r.append(0)
        top=len(Sx)-1
        for i in range(n): v=np.zeros(N+1);v[top*n+i]=1;Ae.append(v);b.append(g[i])
        s=lp(np.r_[np.zeros(N),-1],np.array(A),r,np.array(Ae),b,[(0,None)]*N+[(0,None)])
        d=min([S[a]/len(B) for a,B in enumerate(Sx) if 0<len(B)<n]+[(sum(S[idx[(i,)]] for i in range(n))-S[0])/n,g.min()])
        if S[0]<0:d=-1
        assert (s.status==0)==(d>=-1e-9),(s.status,d)
        if s.status==0:e=max(e,abs(-s.fun-d));pos+=1
        else:neg+=1
    assert e<1e-7;return f'{pos} feasible, {neg} infeasible, max error {e:.1e}'
@chk('13.4 21.1 21.5','LP over all installation and retention paths')
def _():
    e=0
    for _ in range(300):
        a=rng.uniform(10,60);P=rng.uniform(10,120);xi=rng.uniform(0,1);T=int(rng.integers(0,6));Q=rng.uniform(0,a);sg=rng.uniform(-6,8)
        # LP: z_t, q_t
        N=2*(T+1);A=[];r=[];Ae=[[a if i==0 else 1 if i==T+1 else 0 for i in range(N)]]
        for t in range(T):
            v=np.zeros(N);v[t+1]+=a;v[t]-=a+(1-xi)*P;v[T+1+t]-=1;v[T+2+t]+=1;A.append(v);r.append(sg)
            v=np.zeros(N);v[t]=1;v[t+1]=-1;A.append(v);r.append(0)
        c=np.zeros(N);c[T]=-1;s=lp(c,np.array(A) if A else None,r if r else None,np.array(Ae),[Q],[(0,1)]*(T+1)+[(0,None)]*(T+1))
        be=(1-xi)*P/a;Am=1+be
        if sg>=0:
            v=min(1,Am**T*Q/a+sg/a*sum(Am**k for k in range(T)));e=max(e,abs(-s.fun-v))
        zb=rng.uniform(0,1);A2=np.array([np.r_[x,0] for x in A]) if A else None;c=np.zeros(N+1);c[N]=1;ae=np.r_[Ae[0],-1.][None]
        s=lp(c,A2,r if r else None,ae,[0.],[(0,1)]*T+[(zb,1)]+[(0,None)]*(T+2))
        if sg>=0: q=a*max(Am**-T*(zb-sg/a*sum(Am**k for k in range(T))),0)
        else:
            De=-sg/a;rr=De/be if be>0 else np.inf
            q=a*(rr+(zb-rr)*Am**-T) if zb>rr else a*min(z+T*(De-be*z) for z in (zb,min(1,rr)))
        if s.status==0: e=max(e,abs(s.fun-q))
    # 13.4
    z=[min(1,Fr(3,10)*Fr(5,2)**t) for t in range(3)];assert [60*x for x in z]==[18,45,60] and (18+45+7*60)/3==161
    assert e<1e-6;return f'300 projects by LP, max error {e:.1e}; margin 161 reproduced'
@chk('13.5 14.3 14.4','enumeration and iteration')
def _():
    for _ in range(3000):
        D,B,V,rc,ro=rng.uniform(1,10),rng.uniform(0,5),rng.uniform(1,30),*rng.uniform(0,3,2);th=np.linspace(0,1,2001);ok=(th*V>=D+rc)&((1-th)*V>=B+ro);lo,hi=(D+rc)/V,1-(B+ro)/V
        if abs(V-D-B-rc-ro)>.02*V: assert ok.any()==(V>=D+B+rc+ro)
        if ok.any(): assert abs(th[ok].min()-lo)<6e-4 and abs(th[ok].max()-hi)<6e-4
    for _ in range(500):
        n=5;D=rng.integers(0,6,(n,n))*(rng.random((n,n))<.5);np.fill_diagonal(D,0);net=D.sum(0)-D.sum(1);k0=(D>0).sum();k=0
        while 1:
            # find a cycle
            col=[0]*n;cy=None
            def dfs(v,p):
                global _c
                for w in range(n):
                    if D[v,w]:
                        if w in p: return p[p.index(w):]
                        r=dfs(w,p+[w])
                        if r:return r
            for s in range(n):
                cy=dfs(s,[s])
                if cy:break
            if not cy:break
            m=min(D[cy[i],cy[(i+1)%len(cy)]] for i in range(len(cy)))
            for i in range(len(cy)): D[cy[i],cy[(i+1)%len(cy)]]-=m
            k+=1
        assert (D.sum(0)-D.sum(1)==net).all() and k<=k0
    K=100
    for t in range(500): K+=100-80-20
    assert K==100;return '3000 conversions, 500 debt networks reduced to acyclic ones'
@chk('14.6 14.7','simulated populations and exact matrix exponentials')
def _():
    from scipy.linalg import expm
    for _ in range(300):
        a,b,c,d=rng.uniform(.1,2,4);M=np.array([[-a,b],[c,-d]]);ev=np.linalg.eigvals(M).real.max();assert (ev<0)==(a*d>b*c)
        if a*d>b*c*1.02:
            r=math.sqrt((c/d)*(a/b));l=min(a-b*r,d-c/r);assert l>0
            for t in (.3,1,5): 
                x0=rng.uniform(0,1,2);x=expm(M*t)@x0;assert max(x[0],x[1]/r)<=math.exp(-l*t)*max(x0[0],x0[1]/r)+1e-12
    # population chain
    m=3;P0=np.array([[.6,.3,.1],[.2,.6,.2],[.1,.3,.6]]);Q=np.array([[.1,.8,.1],[.3,.3,.4],[.5,.2,.3]]);al=.15
    P=lambda mu:(1-al*mu[0])*P0+al*mu[0]*Q;L=al*abs(Q-P0).sum(1).max()
    for n in (50,400):
        T=6;R=3000;cnt=rng.multinomial(n,[1/3]*3,size=R);mu=np.full(3,1/3);er=abs(cnt/n-mu).sum(1).mean();e0=math.sqrt(m/n);assert er<=e0
        for t in range(1,T+1):
            new=np.zeros_like(cnt)
            for r in range(R):
                p=P(cnt[r]/n)
                new[r]=sum(rng.multinomial(cnt[r,i],p[i]) for i in range(3))
            cnt=new;mu=mu@P(mu);er=abs(cnt/n-mu).sum(1).mean();assert er<=(1+L)**t*e0+math.sqrt(m/n)*sum((1+L)**j for j in range(t))
    return '300 linear systems; 3000 simulated populations of 50 and of 400 agents stay below the bound'
@chk('15.1 15.2 15.3 15.4','LP duality written out separately and breakpoint search')
def _():
    e=0
    for _ in range(300):
        g,k,j=2,1,4;Q=rng.uniform(-.5,1,(g,j));Rm=rng.uniform(0,1,(k,j));u=rng.uniform(.2,2,j);r=rng.uniform(.5,2,k);b=rng.uniform(.1,1,g);x0=u*rng.uniform(0,.3,j);sc=min(1,(r/(Rm@x0)).min());d0=Q@(x0*sc)
        s=lp(np.r_[np.zeros(j),-1],np.vstack([np.c_[-Q,b],np.c_[Rm,np.zeros(k)]]),np.r_[-d0,r],bo=[(0,x) for x in u]+[(0,None)])
        # dual by direct minimisation over (p,q) with s>=p'Q-q'R
        t=lp(np.r_[-d0,r,u],np.c_[Q.T,-Rm.T,-np.eye(j)],np.zeros(j),np.r_[b,np.zeros(k+j)][None],[1.],[(0,None)]*(g+k+j));e=max(e,abs(-s.fun-t.fun))
        m=int(rng.integers(2,5));a=rng.uniform(0,3,m);ka=rng.choice([0,1],m,p=[.2,.8])*rng.uniform(0,1,m);C=lambda a:min(y+np.maximum(a-ka*y,0).sum() for y in [0]+[a[i]/ka[i] for i in range(m) if ka[i]>0])
        e=max(e,abs(C(a)-max(0,-lp(-a,ka[None],[1.],bo=[(0,1)]*m).fun)),max(0,C(a)-min(y+np.maximum(a-ka*y,0).sum() for y in np.linspace(0,30,3001))))
        kk=rng.uniform(.01,1);B=rng.uniform(.5,5);y=np.linspace(0,B,2001);v=((B-y)/m+kk*y).max();e=max(e,abs(v-B*max(1/m,kk)))
        aa=rng.uniform(.1,3);ka_=np.full(m,kk);cc=min(y_+m*max(aa-kk*y_,0) for y_ in (0,aa/kk));e=max(e,abs(cc-aa*min(m,1/kk)))
        cap=rng.uniform(0,5,m);d=np.minimum(B,cap);eta=min(1,B/C(d)) if d.max()>0 else 1
        s=lp(np.r_[np.zeros(m+1),-1],np.vstack([np.c_[-np.eye(m),-ka,d],np.r_[np.ones(m+1),0]]),np.r_[np.zeros(m),B],bo=[(0,None)]*(m+1)+[(0,1)]);e=max(e,abs(-s.fun-eta))
        # 15.2 minimax
        S,z=3,4;W=rng.uniform(.2,1,(S,z));A=np.ones((1,z));p=-lp(np.r_[np.zeros(z),-1],np.c_[-W,np.ones(S)],np.zeros(S),np.r_[np.ones(z),0][None],[1.],[(0,1)]*z+[(None,None)]).fun
        q=lp(np.r_[np.zeros(S),1],np.c_[W.T,-np.ones(z)],np.zeros(z),np.r_[np.ones(S),0][None],[1.],[(0,1)]*S+[(None,None)]).fun;e=max(e,abs(p-q))
    assert e<1e-7;return f'300 technologies, max error {e:.1e}'
@chk('15.6 20.6 22.6','LP over all replacement networks')
def _():
    e=0
    for _ in range(300):
        n,K=4,2;D=rng.integers(0,6,(K,n,n)).astype(float);[np.fill_diagonal(D[k],0) for k in range(K)];net=D.sum(1)-D.sum(2);E=edges(n);B=flowrows(n,E)
        fine=sum(lp(np.ones(len(E)),Ae=B,be=net[k],bo=[(0,None)]*len(E)).fun for k in range(K));co=lp(np.ones(len(E)),Ae=B,be=net.sum(0),bo=[(0,None)]*len(E)).fun
        e=max(e,abs(fine-abs(net).sum()/2),abs(co-abs(net.sum(0)).sum()/2),abs(fine-co-sum(min(np.maximum(net[:,i],0).sum(),np.maximum(-net[:,i],0).sum()) for i in range(n))))
        # eligible-edge dual (15.7)
        v=rng.uniform(.5,1.5,(K,2));ce=rng.uniform(.5,2,(len(E),K));M=np.zeros((n*2,len(E)*K))
        for a,(i,j) in enumerate(E):
            for k in range(K): M[2*j:2*j+2,a*K+k]+=v[k];M[2*i:2*i+2,a*K+k]-=v[k]
        b=M@rng.uniform(0,1,len(E)*K);p=lp(ce.ravel(),Ae=M,be=b,bo=[(0,None)]*M.shape[1]).fun;q=-lp(-b,M.T,ce.ravel(),bo=[(None,None)]*(2*n)).fun;e=max(e,abs(p-q))
    for al in [Fr(i,20) for i in range(21)]: D=Fr(7);assert 1-(1-al)*D/D==al
    assert e<1e-7;return f'300 networks, max error {e:.1e}'
def clear(P,d,e,it_=20000):
    p=d.copy()
    for _ in range(it_):
        q=np.minimum(d,e+P.T@p)
        if abs(q-p).max()<1e-14:break
        p=q
    return p
@chk('16.1 16.3 16.8','iteration against LP and a direct default-set solve')
def _():
    er=0;w=0
    for _ in range(300):
        n=5;D=rng.uniform(0,3,(n,n))*(rng.random((n,n))<.6);np.fill_diagonal(D,0);d=D.sum(1);P=np.where(d[:,None]>0,D/np.where(d>0,d,1)[:,None],0);e=rng.uniform(0,2,n)*(rng.random(n)<.8)
        p=clear(P,d,e);s=lp(-np.ones(n),np.eye(n)-P.T,e,bo=[(0,x) for x in d]);er=max(er,abs(s.x-p).max())
        U=[i for i in range(n) if p[i]<d[i]-1e-9];F=[i for i in range(n) if i not in U]
        if U:
            M=P[np.ix_(U,U)];assert max(abs(np.linalg.eigvals(M)))<1;x=np.linalg.solve(np.eye(len(U))-M.T,e[U]+P[np.ix_(F,U)].T@d[F]);er=max(er,abs(x-p[U]).max())
        v=np.maximum(e+P.T@p-d,0);assert abs(v.sum()-e.sum())<1e-8
        e2=np.maximum(e+rng.normal(0,.7,n),0);v2=np.maximum(e2+P.T@clear(P,d,e2)-d,0);assert abs(v-v2).sum()<=abs(e-e2).sum()+1e-8
        # 16.3 floors
        r=d*rng.uniform(.5,1.02,n);f=np.where(rng.random(n)<.4,rng.uniform(0,1.5,n),0);A=[np.eye(n)-P.T];b=[e]
        for i in range(n):
            if f[i]>0:A.append(-P.T[i][None]);b.append([e[i]-d[i]-f[i]])
        s=lp(np.zeros(n),np.vstack(A),np.concatenate(b),bo=None if (r>d).any() else list(zip(r,d))) if not (r>d).any() else None
        if s is not None: assert (s.status==0)==bool((p>=r-1e-9).all() and (v>=f-1e-9).all());w+=1
    # chain
    for k in range(1,8):
        n=k+1;P=np.zeros((n,n));
        for i in range(k):P[i,i+1]=1
        d=np.r_[np.ones(k),0];e=np.zeros(n);e[0]=.3;assert abs(clear(P,d,e).sum()-.3*k)<1e-12
    assert er<1e-6;return f'300 networks, max error {er:.1e}; {w} floor tests agree'
@chk('16.4 16.5','LP over transfers and over ownership shares')
def _():
    k=[0,0]
    for _ in range(500):
        n,S=4,3;e=rng.uniform(0,3,(S,n));D=rng.uniform(0,1,(n,n));np.fill_diagonal(D,0);ni=D.sum(0)-D.sum(1);f=rng.uniform(0,1.6,(S,n));l=np.max(np.maximum(-e,f-e-ni),0)
        s=lp(np.zeros(n),-np.eye(n),-l,np.ones((1,n)),[0.],[(None,None)]*n);assert (s.status==0)==(l.sum()<=0);k[s.status==0]+=1
        # 16.5
        K,J=2,3;v=rng.uniform(0,2,(J,S));f=rng.uniform(0,2.1,(K,S))
        A=np.zeros((K*S,K*J));
        for a in range(K):
            for s_ in range(S):
                for j in range(J):A[a*S+s_,a*J+j]=-v[j,s_]
        Ae=np.tile(np.eye(J),(1,K));p=lp(np.zeros(K*J),A,-f.ravel(),Ae,np.ones(J),[(0,1)]*(K*J))
        # dual: max sum lam f - sum_j w_j, w_j>= sum_s lam_ks v_js, sum lam=1
        M=[];
        for a in range(K):
            for j in range(J):
                r=np.zeros(K*S+J);r[a*S:(a+1)*S]=v[j];r[K*S+j]=-1;M.append(r)
        q=lp(np.r_[-f.ravel(),np.ones(J)],np.array(M),np.zeros(K*J),np.r_[np.ones(K*S),np.zeros(J)][None],[1.],[(0,None)]*(K*S)+[(None,None)]*J)
        assert (p.status==0)==(q.fun>=-1e-9)
    return f'500 pairs of problems ({k[1]} transfer problems feasible), no disagreement'
@chk('17.2 17.3 17.4','LP for reserves on dated networks')
def _():
    er=0
    for _ in range(300):
        n=4;E=edges(n);B=flowrows(n,E);S=2;c=rng.uniform(0,2,(S,len(E)));d=rng.uniform(-2,2,(S,n));J=[0,1]
        cut=lambda s,A:d[s][A].sum()-sum(c[s,k] for k,(i,j) in enumerate(E) if i not in A and j in A)
        for s in range(S):
            r=lp(np.r_[np.zeros(len(E)),1,1],np.c_[-B,-np.eye(n)[:,:2]],-d[s],bo=[(0,x) for x in c[s]]+[(0,None)]*2);ok=all(cut(s,A)<=1e-12 for A in subs(n) if not set(A)&{0,1});assert ok==(r.status==0)
            if ok: er=max(er,abs(r.fun-max(0,max(cut(s,A) for A in subs(n) if set(A)&{0,1}))))
        NE=len(E);A=np.zeros((2*n,2*NE+2));A[:n,:NE]=-B;A[n:,NE:2*NE]=-B
        for z in (0,1):A[z,2*NE+z]=A[n+z,2*NE+z]=-1
        r=lp(np.r_[np.zeros(2*NE),1,1],A,-d.ravel(),bo=[(0,x) for x in c.ravel()]+[(0,None)]*2)
        rows=[[-1. if z in A_ else 0 for z in (0,1)] for s in range(S) for A_ in subs(n)];rh=[-cut(s,A_) for s in range(S) for A_ in subs(n)];q=lp([1,1],np.array(rows),rh,bo=[(0,None)]*2);assert r.status==q.status
        if r.status==0:er=max(er,abs(r.fun-q.fun))
        dm=d.max(0);cm=c.min(0);r=lp(np.zeros(NE),-B,-dm,bo=[(0,x) for x in cm]);assert (r.status==0)==all(dm[A_].sum()<=sum(cm[k] for k,(i,j) in enumerate(E) if i not in A_ and j in A_)+1e-12 for A_ in subs(n))
        H,V,pi=rng.uniform(0,3,(3,4));R=np.maximum(H-V,0);er=max(er,abs(lp(pi,-np.eye(4),V-H,bo=[(0,None)]*4).fun-pi@R))
    assert er<1e-7;return f'300 networks, max error {er:.1e}'
@chk('17.5 17.6','every policy tree enumerated')
def _():
    c=0
    for _ in range(150):
        # depth-3 tree, 2 actions, 2 outcomes
        def mk(h): return ('T',int(rng.integers(-3,6))) if h==0 or rng.random()<.1 else ('N',[[(int(rng.integers(-5,6)),mk(h-1)) for _ in range(2)] for _ in range(2)])
        s=mk(3)
        def pol(s):  # list of list of cash paths
            if s[0]=='T': return [[(s[1],)]]
            o=[]
            for a in s[1]:
                for x in it.product(*[[[(r,)+p for p in P] for P in pol(t)] for r,t in a]): o.append([p for X in x for p in X])
            return o
        def F(s):
            if s[0]=='T': r={(max(0,-s[1]),s[1])}
            else:
                r=set()
                for a in s[1]:
                    for x in it.product(*[F(t) for _,t in a]): r.add((max([0]+[q[0]-e[0] for q,e in zip(x,a)]),min(q[1]+e[0] for q,e in zip(x,a))))
            return {p for p in r if not any(q!=p and q[0]<=p[0] and q[1]>=p[1] for q in r)}
        fs=F(s);br=[(max(0,max(-sum(p[:k]) for p in P for k in range(len(p)+1))),min(sum(p) for p in P)) for P in pol(s)]
        def K(s,z): return max(0,z-s[1]) if s[0]=='T' else min(max(max(0,K(t,z)-r) for r,t in a) for a in s[1])
        for z in range(0,14):
            k=min(max(a,z-v) for a,v in br);assert k==min(max(a,z-v) for a,v in fs)==K(s,z)
        for c0 in range(0,14):
            W=[v for a,v in br if a<=c0];assert (max(W) if W else None)==(max([v for a,v in fs if a<=c0]) if any(a<=c0 for a,v in fs) else None)
        c+=len(br)
    return f'150 information trees, {c} policies, exact'
@chk('17.7','heat smoothing on a grid')
def _():
    g=np.arange(64)*2*np.pi/64
    for _ in range(50):
        a=rng.normal(size=5);f=np.abs(sum(a[k]*np.cos(k*g+rng.uniform(0,6)) for k in range(5)));L=sum(k*abs(a[k]) for k in range(5));t=rng.uniform(.01,.5);kk=np.fft.fftfreq(64,1/64);h=np.fft.ifft(np.fft.fft(f)*np.exp(-t*kk**2)).real;assert abs(h-f).max()<=L*math.sqrt(2*t)+1e-9
    x=np.linspace(0,2*np.pi,41);X=np.meshgrid(x,x,x);m=2+.25*sum(np.cos(y) for y in X);assert abs(m.min()-1.25)<1e-12 and 3/(4*2**.5)<1.25 and 2-.75*math.exp(-.25)>=1.25
    for _ in range(50):
        n=4;c=rng.uniform(0,1,(n,n));np.fill_diagonal(c,0);d=rng.normal(size=n);mA={sum(1<<i for i in A):cin(c,A)-d[A].sum() for A in subs(n,True)}
        for T in range(1,1<<n):
            v=sum((-1)**(bin(T).count('1')-bin(S).count('1'))*mA[S] for S in range(1<<n) if S&~T==0);I=[i for i in range(n) if T>>i&1]
            w=c[:,I[0]].sum()-d[I[0]] if len(I)==1 else -(c[I[0],I[1]]+c[I[1],I[0]]) if len(I)==2 else 0;assert abs(v-w)<1e-9
    return '50 functions, the worked certificate and 50 cut expansions'
save('results_contracts_and_clearing')
