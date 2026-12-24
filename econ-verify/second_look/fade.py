"""Power of a single seller under added-up records in EVERY equilibrium; records from any trades; tradable records; audits; the German gas rule."""
import numpy as np
rng=np.random.default_rng(2412)
def econ():
    a,e,k0,k1,k2=rng.uniform(1.5,4),rng.uniform(.4,2.5),rng.uniform(0,1),rng.uniform(0,1.5),rng.uniform(0,1);b=rng.uniform(.3,1.5)
    kind=rng.integers(3)
    u={0:lambda q:a-b*q**e,1:lambda q:a*np.exp(-b*q),2:lambda q:a/(1+q)**e}[int(kind)]
    return u,(lambda q:k0*q+k1*q**2/2+k2*q**3/3),(lambda q:k0+k1*q+k2*q*q)
def lemma():
    n=acc=0;w1=w2=w3=9.
    for _ in range(60000):
        u,G,m=econ();top=3.;d=rng.uniform(.3,.97);g=np.linspace(0,top,3001);ok=u(g)>m(g)
        T=int(rng.integers(1,60));Q=rng.uniform(0,top);kind=rng.integers(3)
        S=rng.uniform(0,top,T) if kind==0 else np.clip(Q+np.cumsum(rng.normal(0,.3,T)),0,top) if kind==1 else np.clip(Q+(rng.uniform(0,top)-Q)*(1-rng.uniform(0,1)**np.arange(1,T+1)),0,top)
        # after T the path rests at S[-1]
        w=d**np.arange(T);w[-1]/=(1-d);P=np.empty(T);P[-1]=u(S[-1])
        for t in range(T-2,-1,-1):P[t]=(1-d)*u(S[t])+d*P[t+1]
        prev=np.r_[Q,S[:-1]];dd=d**np.arange(T)
        V=(dd*P*(S-prev)).sum()/(1-d)-(w*(G(S)-G(Q))).sum();V2=(w*(u(S)*(S-Q)-G(S)+G(Q))).sum()
        w1=min(w1,-abs(V-V2)/(1+abs(V)));n+=1
        if V<0:continue
        acc+=1;s=u(Q)-m(Q)
        if s>0:w2=min(w2,P[0]-m(Q))
        elif s<0:w3=min(w3,m(Q)-P[0])
    print('price lemma: %d paths, identity error %.1e; %d with a value of at least zero: price less marginal cost never below %.1e (below the efficient quantity), never above %.1e (above it)'%(n,-w1,acc,w2,-w3))
def linear_family():
    for d in (.5,.8,.9,.96,.99):
        c=1/(1+(1-d)**.5);f=lambda g:g*(1-g)/((1-d*g)*(1-d*g*g));w=f(c);lo,hi=c,1.
        g=np.linspace(c,1,2000001);i=np.where(f(g)>=w-1e-13)[0][-1];G=g[i]
        # total gain from trade W=-(x^2)/2, v(x)=max_y (x-y)y=x^2/4
        S=sum((G**t)**2/4 for t in range(20000));B=.5/(1-d)**2
        print('discount %.2f: factor a year without memory %.4f, slowest geometric path held up by fear of it %.4f, half gone after %.1f years; sum of v %.2f <= bound %.1f'%(d,c,G,np.log(.5)/np.log(G),S,B))
def any_records():
    # quasi-Cobb-Douglas exchange from arbitrary allocations: efficient after one market, then at rest
    bad=0.;w=9.
    for _ in range(2000):
        n,k=int(rng.integers(2,6)),int(rng.integers(2,5));a=rng.dirichlet(np.ones(k),n);q=rng.exponential(1,(n,k));
        def eq(q):
            p=np.ones(k)/k
            for _ in range(20000):
                D=(a*(q@p)[:,None]).sum(0)
                if abs(D/p/q.sum(0)-1).max()<1e-12:break
                p=D/q.sum(0);p/=p.sum()
            return p,a*(q@p)[:,None]/p
        p,x=eq(q);U=(a*np.log(x/q)).sum(1);w=min(w,U.min());p2,x2=eq(x);bad=max(bad,abs(x2-x).max(),np.ptp(a/x/p*(x@p)[:,None]))
    print('records of any trades, 2000 economies: least change of utility %.1e; largest move in the next year and gap between marginal rates %.1e'%(w,bad))
def tradable():
    worst=0
    for _ in range(3000):
        n=int(rng.integers(2,9));a=rng.uniform(1,5,n);b=rng.uniform(.3,2,n);k=rng.uniform(.3,2);e=rng.uniform(-3,3)
        # demand a-b(p-e), supply k(p-e)
        z=a.sum()/(b.sum()+k);p=z+e;q=a-b*(p-e);W=((a*q-q*q/2)/b).sum()-(k*(p-e))**2/(2*k);z=a.sum()/(b.sum()+k);q0=a-b*z;W0=((a*q0-q0*q0/2)/b).sum()-(k*z)**2/(2*k);worst=max(worst,abs(W-W0))
    print('records traded at any quoted price: largest loss of total gain %.1e'%worst)
def audits():
    for m in (99,299):
        r=[]
        for law in (lambda s:rng.normal(0,1,s),lambda s:rng.standard_t(1.2,s),lambda s:rng.exponential(1,s)):
            x=law((20000,m)).min(1);pop=np.sort(law(2000000));sh=np.searchsorted(pop,x)/len(pop);r+=[sh.mean(),(sh>.01).mean()]
        print('%d audits: mean share below the lowest audited gain, chance that it exceeds one percent, three laws:'%m,np.round(r,4),'; theory %.4f %.4f'%(1/(m+1),.99**m))
def gas():
    q,p0,p1=20000,.0706,.2004;extra=(p1-p0)*q;paid=.8*q*(p1-.12);print('gas: old bill %.0f, extra cost of the old quantity %.0f, German payment %.0f (%.1f%%), payment from records %.0f'%(p0*q,extra,paid,100*paid/extra,extra))
    for s in (0,.1,.2):print('  gas saved %.0f%%: bill after German payment %.0f, after payment from records %.0f'%(100*s,q*(1-s)*p1-paid,q*(1-s)*p1-extra))
lemma();linear_family();any_records();tradable();audits();gas()
