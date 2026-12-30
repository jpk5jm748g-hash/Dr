"""Attacks on the theorems of Chapters 77 and 78 (and 75.15): exact or high-precision checks on random cases."""
import random, math, itertools, sys
from fractions import Fraction as F
from math import comb
random.seed(20261230); R=random.Random(7)
def say(n,c,b,extra=''): print('%-44s cases %8d  violations %d %s'%(n,c,b,extra),flush=True)
def fr(a,b,d=1000): return F(R.randint(int(a*d),int(b*d)),d)
# 77.1 trade
b=c=0
for _ in range(100000):
    a=[[F(R.randint(1,60)) for _ in range(2)] for _ in range(2)]
    x,y=a[0][0]/a[0][1],a[1][0]/a[1][1]
    if x>=y: continue
    t=F(R.randint(1,99),100); p=x+t*(y-x); c+=1
    if not(p/a[0][0]>1/a[0][1] and 1/(p*a[1][1])>1/a[1][0]): b+=1
say('77.1(i) trade',c,b)
b=c=0
for _ in range(200000):
    t2,t1=sorted((fr(0.01,.99),fr(0.01,.99)))
    if t1==t2: continue
    p2,p1=sorted((fr(-1,1),fr(-1,1)))
    if p1==p2: continue
    d=(p1-p2)/(t1-t2); w2=p1-t1*d; w1=w2+d; c+=1
    if not(w1>p1>p2>w2): b+=1
say('77.1(ii) who loses',c,b)
# 77.2(i) top rate: v(e)=e^k/k, finite types
b=c=0
for _ in range(20000):
    n=R.randint(2,5);th=sorted(R.uniform(.5,5) for _ in range(n));k=R.uniform(1.3,4);T=th[-1]
    y=R.uniform(.05,.98)*T**(k/(k-1)); mr=(y/T)**(k-1)/T
    if mr>=1: continue
    dy=1e-3*y; u=lambda c_,yy,t:c_-(yy/t)**k/k
    dc=((y+dy)/T)**k/k-(y/T)**k/k
    if dc>=dy: continue
    c+=1
    if any(u(dc,y+dy,t)>u(0,y,t)+1e-13 for t in th[:-1]): b+=1
say('77.2(i) the last person',c,b)
# 77.2(ii) Cobb-Douglas baskets, different rates -> income tax
b=c=0
for _ in range(50000):
    k=R.randint(2,4);s=[R.random()+.05 for _ in range(k)];S=sum(s);s=[z/S for z in s]
    p=[R.uniform(.2,3) for _ in range(k)];q=[z*R.uniform(1,2) for z in p];m=R.uniform(.5,10)
    x=[s[i]*m/q[i] for i in range(k)];phi=sum(s[i]*math.log(x[i]) for i in range(k))
    e=math.exp(phi-sum(s[i]*math.log(s[i]/p[i]) for i in range(k)))
    c+=1
    if e>sum(p[i]*x[i] for i in range(k))*(1+1e-12): b+=1
say('77.2(ii) one tax is enough',c,b)
# 77.4 capital, f=k^a-dk
b1=b2=c=0
for _ in range(20000):
    a=R.uniform(.15,.7);d=R.uniform(.02,.15);n=R.uniform(0,.05);k=R.uniform(.5,60)
    f=lambda z:z**a-d*z; r=a*k**(a-1)-d
    if abs(r-n)<1e-4: continue
    c+=1
    if r<n:
        e=k*1e-5
        if not n*e-(f(k)-f(k-e))>0: b1+=1
    else:
        # try to beat the constant path: more in period 0, not less later; capital must hit zero
        z=k;c0=f(k)-n*k;ok=False
        z=(f(z)+z-c0-1e-3*k)/(1+n)
        for t in range(200000):
            if z<=0: ok=True;break
            nz=(f(z)+z-c0)/(1+n)
            if nz>=z and z<k*(1-1e-9) : break
            z=nz
        if not ok: b2+=1
say('77.4 too much capital',c,b1+b2)
# 77.6 public good v=a_i sqrt G
b=c=0
for _ in range(50000):
    n=R.randint(2,8);a=[R.uniform(.1,5) for _ in range(n)];ka=R.uniform(.2,3)
    G=(sum(a)/(2*ka))**2;G0=(max(a)/(2*ka))**2;pr=[z/(2*math.sqrt(G)) for z in a];c+=1
    if abs(sum(pr)-ka)>1e-9 or G0>=G or any(a[i]*math.sqrt(G)-pr[i]*G<0 for i in range(n)): b+=1
say('77.6 public goods',c,b)
# 77.8 discrimination, linear demand per group
b=c=0
for _ in range(100000):
    k=R.randint(2,5);A=[fr(1,10) for _ in range(k)];B=[fr(.2,3) for _ in range(k)];cst=fr(0,1);p=cst+fr(.01,3)
    q=[max(F(0),(A[i]-p)/B[i]) for i in range(k)];q2=[max(F(0),(A[i]-(cst+fr(0,4)))/B[i]) for i in range(k)]
    U=lambda i,z:A[i]*z-B[i]*z*z/2;W=lambda z:sum(U(i,z[i])-cst*z[i] for i in range(k))
    if sum(q2)<=sum(q):
        c+=1
        if W(q2)>W(q): b+=1
say('77.8(i) discrimination',c,b)
# 78.1 jury, exact
b=c=0
def P(n,p): m=n//2; return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(m+1,n+1))
for _ in range(1500):
    m=R.randint(0,15);p=F(R.randint(1,99),100);c+=1
    if P(2*m+3,p)-P(2*m+1,p)!=(2*p-1)*comb(2*m+1,m)*(p*(1-p))**(m+1): b+=1
say('78.1(i) jury',c,b)
b=c=0
for _ in range(400):
    n=R.randint(2,6);p=[R.uniform(.05,.95) for _ in range(n)];w=[math.log(z/(1-z)) for z in p]
    def acc(rule):
        s=0
        for v in itertools.product((1,-1),repeat=n):
            pr=1
            for i in range(n): pr*=p[i] if v[i]==1 else 1-p[i]
            s+=pr*rule(v)
        return s
    best=sum(max(math.prod(p[i] if v[i]==1 else 1-p[i] for i in range(n)),math.prod(p[i] if v[i]==-1 else 1-p[i] for i in range(n))) for v in itertools.product((1,-1),repeat=n))/2
    mine=acc(lambda v:1. if sum(w[i]*v[i] for i in range(n))>1e-12 else .5 if abs(sum(w[i]*v[i] for i in range(n)))<=1e-12 else 0.)
    c+=1
    if mine<best-1e-9: b+=1
say('78.1(ii) weights',c,b)
# 78.2 May: all rules for n=2,3 that are anonymous, neutral, responsive
for n in (2,3):
    st=[(a,bb) for a in range(n+1) for bb in range(n+1-a)];half=[s for s in st if s[0]>s[1]];good=[]
    for v in itertools.product((-1,0,1),repeat=len(half)):
        r={s:v[i] for i,s in enumerate(half)};r.update({(y,x):-z for (x,y),z in list(r.items())});r.update({(a,a):0 for a in range(n+1) if (a,a) in st})
        ok=True
        for (a,bb) in st:
            for s2 in ((a+1,bb),(a+1,bb-1)):
                if s2 in r and r[(a,bb)]>=0 and r[s2]!=1: ok=False
        if ok: good.append(r)
    say('78.2 May, all rules n=%d'%n,3**len(half),0 if len(good)==1 and all(z==(x>y)-(x<y) for (x,y),z in good[0].items()) else 1)
# 78.3 agenda
b=c=0
for _ in range(100000):
    n=R.choice((3,5,7,9));k=(n+1)//2
    x=[F(R.randint(0,20)) for _ in range(n)]
    if R.random()<.2: x=[F(0)]*n;x[R.randrange(n)]=F(1)
    if sum(x)==0: continue
    x=[z/sum(x) for z in x];y=[F(R.randint(1,20)) for _ in range(n)];y=[z/sum(y) for z in y]
    o=sorted(range(n),key=lambda i:x[i]);poor,rich=o[:k],o[k:];s=sum(x[i] for i in rich)
    a=[F(0)]*n
    for i in poor:a[i]=x[i]+s/k
    j=min(poor,key=lambda i:a[i]);e=min(min(y)/2,F(1,4*n));d=[F(0)]*n
    for i in rich:d[i]=e
    d[j]=1-e*(k-1);maj=lambda u,v:2*sum(v[i]>u[i] for i in range(n))>n;c+=1
    if not(sum(a)==sum(d)==sum(y)==1 and maj(x,a) and maj(a,d) and maj(d,y)): b+=1
say('78.3 agenda in three votes',c,b)
# 78.4 lottery of seats
b=c=0
for _ in range(3000):
    s=R.randint(2,7);P_=[R.randint(1,200) for _ in range(s)];h=R.randint(1,15);T=sum(P_)
    q=[F(h*z,T) for z in P_];Q=[F(0)]
    for z in q:Q.append(Q[-1]+z)
    # exact mean over U: breakpoints are the fractional parts of Q
    br=sorted({z-math.floor(z) for z in Q}|{F(0),F(1)});mean=[F(0)]*s
    for u0,u1 in zip(br,br[1:]):
        U=(u0+u1)/2;cnt=[math.floor(Q[i+1]-U)-math.floor(Q[i]-U) for i in range(s)]
        if sum(cnt)!=h or any(cnt[i] not in(math.floor(q[i]),math.ceil(q[i])) for i in range(s)): b+=1
        for i in range(s):mean[i]+=cnt[i]*(u1-u0)
    c+=1
    if mean!=q: b+=1
say('78.4(ii) seats by lot',c,b)
A=(5002,667,667,664);B=(399,199,50,52)
say('78.4(i) example',1,0 if sum(A)==7000 and sum(B)==700 and F(A[0],A[3])<F(B[0],B[3]) else 1)
# 78.5 third candidate: exact chances
def ties(n,a,b_,c_):
    lf=[0.]
    for i in range(1,n+3):lf.append(lf[-1]+math.log(i))
    la,lb,lc=math.log(a),math.log(b_),math.log(c_);AB=AC=0.
    for x in range(n+1):
        for y in (x-1,x,x+1):
            z=n-x-y
            if y>=0 and z>=0 and z<=max(x,y): AB+=math.exp(lf[n]-lf[x]-lf[y]-lf[z]+x*la+y*lb+z*lc)
            z,w=y,n-x-y
            if z>=0 and w>=0 and w<=max(x,z): AC+=math.exp(lf[n]-lf[x]-lf[z]-lf[w]+x*la+z*lc+w*lb)
    return AB,AC
b=c=0
for a,b_,c_ in ((.4,.35,.25),(.45,.3,.25),(.36,.33,.31),(.5,.3,.2)):
    r=[ties(n,a,b_,c_) for n in(200,800,3200)];q=[y/x for x,y in r];c+=1
    if not(q[0]>q[1]>q[2]): b+=1
    print('    third candidate',a,b_,c_,['%.2e'%z for z in q])
say('78.5 deserted',c,b)
# 78.7 fronts: spread and sum; grid attack on the value
b=c=0
for n in range(2,8):
    for _ in range(3000):
        g=[2]*(n//2) if n%2==0 else [3]+[2]*((n-3)//2);v=[]
        for k in g:
            if k==2:u=R.uniform(0,2/n);v+=[u,2/n-u]
            else:
                z=R.uniform(-1,1);ph=R.uniform(0,2*math.pi);rr=math.sqrt(1-z*z);x,y=rr*math.cos(ph),rr*math.sin(ph)
                v+=[(1+x*math.cos(t)+y*math.sin(t))/n for t in(0,2*math.pi/3,4*math.pi/3)]
        c+=1
        if abs(sum(v)-1)>1e-9 or min(v)<-1e-12 or max(v)>2/n+1e-12: b+=1
say('78.7 joint draw',c,b)
# 78.8 search: finite worths, exact
b=c=0
for _ in range(3000):
    k=R.randint(2,6);w=sorted(F(R.randint(0,100)) for _ in range(k));p=[F(R.randint(1,9)) for _ in range(k)];S=sum(p);p=[z/S for z in p]
    co=F(R.randint(1,60),10);EX=lambda z:sum(p[i]*max(w[i]-z,0) for i in range(k))
    if EX(F(0))<co: continue
    lo,hi=F(0),F(100)
    for _ in range(40):
        m=(lo+hi)/2
        if EX(m)>co:lo=m
        else:hi=m
    z=float(hi)
    # best search by dynamic programming with n options
    v={x:float(x) for x in w+[F(0)]};c+=1
    for n in range(1,40):
        v={x:max(float(x),sum(float(p[i])*v[max(x,w[i])] for i in range(k))-float(co)) for x in v}
    # nothing in hand: v[0] must not exceed the reservation worth, and stopping begins there
    if v[F(0)]>z+1e-6 or any((v[x]>float(x)+1e-9)!=(float(x)<z-1e-6) for x in w if abs(float(x)-z)>1e-6): b+=1
say('78.8 search',c,b)
# 78.9 error and time, exact by linear recursion
b=c=0
for a in range(1,12):
    for p in (.55,.6,.7,.85):
        e=1/(1+(p/(1-p))**a);t=a*(1-2*e)/(2*p-1)
        N=2*a-1;pr=[0.]*(2*a+1);pr[a]=1.;er=0.;T=0.
        for s in range(200000):
            nx=[0.]*(2*a+1);al=0.
            for i in range(1,2*a):
                nx[i+1]+=pr[i]*p;nx[i-1]+=pr[i]*(1-p);al+=pr[i]
            T+=al;er+=nx[0];nx[0]=nx[2*a]=0.;pr=nx
            if al<1e-15:break
        c+=1
        if abs(er-e)>1e-9 or abs(T-t)>1e-7*max(1,t): b+=1
say('78.9 fast or right',c,b)
# 78.11 back to the mean, discrete, exact
b=c=0
for _ in range(20000):
    th=[(F(R.randint(-9,9)),F(R.randint(1,9))) for _ in range(R.randint(1,5))]
    e=[(F(R.randint(-9,9)),F(R.randint(1,9))) for _ in range(R.randint(2,5))];m=sum(x*y for x,y in e)/sum(y for x,y in e);e=[(x-m,y) for x,y in e]
    cu=F(R.randint(-12,12));num=den=fut=F(0)
    for x,p in th:
        for y,q in e:
            if x+y>=cu: den+=p*q;num+=p*q*(x+y);fut+=p*q*x
    if den==0: continue
    c+=1
    if fut>num: b+=1
say('78.11 back to the mean',c,b)
# 78.12 neighborhoods
b=c=0
for _ in range(20000):
    N=2*R.randint(4,20);v=sorted((R.random() for _ in range(N+1)),reverse=True)
    u={};h=N//2
    maj=sorted((R.uniform(.5,.9) for _ in range(h)),reverse=True);mi=sorted((R.uniform(0,.45) for _ in range(h)),reverse=True)
    u[h]=1.
    for i in range(1,h+1):u[h+i]=R.uniform(.5,.9);u[h-i]=mi[i-1]
    # condition u(z)>u(1-z') for z>=z'>1/2 holds since all majorities are above .5 and minorities below .45
    c+=1;s=h+2;bad=False
    while s<N:
        if not u[s+1]>u[N-s]: bad=True
        if u[N-s+1]>u[s]: bad=True
        s+=1
    if bad or not u[N]<u[h]: b+=1
say('78.12 neighborhoods',c,b)
# 78.13 languages
b=c=0
for _ in range(400):
    a=R.choice((R.uniform(.3,.9),R.uniform(1.1,2.5)));s=R.uniform(.2,.8);r=((1-s)/s)**(1/(a-1));xs=r/(1+r);x=R.uniform(.05,.95)
    if abs(x-xs)<.02 or not .001<xs<.999: continue
    x0=x
    for _ in range(60000):x=min(1-1e-15,max(1e-15,x+.02*((1-x)*s*x**a-x*(1-s)*(1-x)**a)))
    c+=1
    if a>1: ok=(x>.999 if x0>xs else x<.001) or abs(x-round(x))<.02
    else: ok=abs(x-xs)<1e-3
    if not ok: b+=1
say('78.13 languages',c,b)
# 78.16 fairness identity, 78.17 persuasion, 78.18 instrument
b=c=0
for _ in range(100000):
    tp,fp,fn,tn=[F(R.randint(1,50)) for _ in range(4)];n=tp+fp+fn+tn;p=(tp+fn)/n;v=tp/(tp+fp);m=fn/(tp+fn);c+=1
    if fp/(fp+tn)!=p/(1-p)*(1-v)/v*(1-m): b+=1
say('78.16 fairness',c,b)
b=c=0
for _ in range(100000):
    ta=F(R.randint(2,99),100);pi=ta*F(R.randint(1,99),100);y=pi*(1-ta)/((1-pi)*ta);yes=pi+(1-pi)*y;c+=1
    if not(0<=y<=1 and yes==pi/ta and pi/yes==ta): b+=1
    k=R.randint(2,5);A_=[(F(R.randint(1,9)),F(R.randint(1,9))) for _ in range(k)];s1=sum(x for x,_ in A_);s0=sum(z for _,z in A_)
    act=sum(pi*x/s1+(1-pi)*z/s0 for x,z in A_ if pi*x/s1>=ta*(pi*x/s1+(1-pi)*z/s0))
    if act>pi/ta: b+=1
say('78.17 persuasion',c,b)
b=c=0
for _ in range(50000):
    n=R.randint(3,9);ty=[R.choice('acn') for _ in range(n)]
    if 'c' not in ty: continue
    y0=[fr(-5,5) for _ in range(n)];y1=[fr(-5,5) for _ in range(n)];ep=fr(0,1);dr=[ep*F(R.randint(-10,10),10) for _ in range(n)]
    Y=lambda i,z:(y1[i] if ty[i]=='a' or (ty[i]=='c' and z) else y0[i])+(dr[i] if z else 0)
    num=sum(Y(i,1)-Y(i,0) for i in range(n))/n;ka=F(ty.count('c'),n);eff=sum(y1[i]-y0[i] for i in range(n) if ty[i]=='c')/ty.count('c');c+=1
    if abs(num/ka-eff)>ep/ka: b+=1
say('78.18 a lot partly obeyed',c,b)
# 78.19 brackets and equilibria
b=c=0
for _ in range(300):
    n=R.randint(3,5);m=R.randint(1,14);cl=[[(i,R.random()<.5) for i in R.sample(range(n),3)] for _ in range(m)]
    sat=any(all(any(v[i]==s for i,s in q) for q in cl) for v in itertools.product((0,1),repeat=n))
    # a pure equilibrium: for each bracket pair, some of the four plays must be stable
    def stable(true): 
        for x in(0,1):
            for y in(0,1):
                pay=lambda x,y:(0,0) if true else ((1,-1) if x==y else (-1,1))
                if pay(1-x,y)[0]<=pay(x,y)[0] and pay(x,1-y)[1]<=pay(x,y)[1]: return True
        return False
    eq=any(all(stable(any(v[i]==s for i,s in q)) for q in cl) for v in itertools.product((0,1),repeat=n));c+=1
    if eq!=sat: b+=1
say('78.19 hard equilibria',c,b)
print('done')
