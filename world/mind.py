# Checks of 70.77 to 70.88 and 69.75 to 69.78
import itertools,math,random
from fractions import Fraction as Fr
import numpy as np
R=random.Random(11);g=np.random.default_rng(11)
bad=0
for _ in range(20000):                      # putting off: compare all plans
    c=Fr(R.randint(1,30));b=Fr(R.randint(1,9),R.randint(1,5));be=Fr(R.randint(0,19),20);T=R.randint(2,40);f=c+Fr(1,9)
    today=-c+be*b*T;bad+=(today>=be*(-c+b*(T-1)))!=(c*(1-be)<=be*b)
    plans=[-f+be*(-f*(d-1)-c+b*(T-d)) for d in range(1,T+1)]+[-f-be*f*T];bad+=today<=max(plans)
print('putting off: violations',bad)
bad=0                                        # fines
for _ in range(5000):
    B=[Fr(R.randint(0,40),2) for _ in range(12)];h=Fr(R.randint(0,40),2);m=Fr(R.randint(0,40),2);W=lambda z:sum(x-h for x in B if x>z)
    for z in range(0,41):
        z=Fr(z,2);bad+=W(z)>W(h);bad+=(m<=h and z<m and W(z)>W(m))
    bad+=W(h)-W(h+m)>m*sum(h<x<=h+m for x in B)
print('fines: violations',bad)
bad=0                                        # witnesses
for n in range(2,30):
    for r in np.linspace(.02,.98,30):
        q=r**(1/(n-1));bad+=abs(q**(n-1)-r)>1e-9;bad+=n>2 and r**(n/(n-1))<r**((n-1)/(n-2))-1e-12
print('witnesses: violations',bad)
def giveup(th,ka,A,B,N,n):                   # exact probability of giving up between N and n tries
    P={0:1.0};out=0
    for k in range(n+1):
        if k>=N:
            for s in [s for s in P if (A+s)/(A+B+k)<ka-1e-12]:out+=P.pop(s)
        Q={}
        for s,p in P.items():Q[s]=Q.get(s,0)+p*(1-th);Q[s+1]=Q.get(s+1,0)+p*th
        P=Q
    return out
bad=cnt=0;ex=[]
for th in (.3,.5,.7,.9):
    for ka in (.1,.2,.4,.6):
        if ka>=th:continue
        for A,B in((1,1),(.5,3),(1,9)):
            D=th-ka;d=(A+B)*ka-A;N=max(1,math.ceil(2*d/D));N0=giveup(th,ka,A,B,0,300)
            for k in(N,2*N,4*N):
                p=giveup(th,ka,A,B,k,300);u=math.exp(-k*D*D/2)/(1-math.exp(-D*D/2));cnt+=1;bad+=p>u+1e-9
            if (A,B)==(1,1):ex.append((th,ka,round(N0,3),round(giveup(th,ka,A,B,20,300),4)))
print('giving up: cases',cnt,'above the bound',bad,'| chance, threshold, gives up without help, after 20 paid tries',ex)
def bias(p,q,n=4000,M=4000):                 # one reader
    D=np.zeros(M,int)
    for _ in range(n):
        t=g.random(M)<p;s=np.where(t,1,-1);mis=g.random(M)<q;s=np.where((D*s<0)&mis,-s,s);D+=s
    return (D<0).mean()
print('one biased reader, p .6: part on the false side for q=.05,.10,.16,.25,.40',[round(float(bias(.6,q)),3) for q in(.05,.1,.16,.25,.4)])
p,q=.6,.4;t=g.random(2000000)<p;m1=g.random(2000000)<q;same=~m1;print('two opposed readers: counted',round(float(same.mean()),4),'true among counted',round(float(t[same].mean()),4))
def herd(p,M=200000):
    D=np.zeros(M,int)
    for _ in range(200):
        s=np.where(g.random(M)<p,1,-1);D=np.where(np.abs(D)>=2,D+np.sign(D),D+s)
    return (D<0).mean()
print('herds: wrong',[(p,round(float(herd(p)),4),round((1-p)**2/(p*p+(1-p)**2),4)) for p in(.55,.6,.7)])
from math import comb
print('250 alone wrong at most',round(math.exp(-2*250*.01),4),'exact',sum(comb(250,k)*.6**k*.4**(250-k) for k in range(126)))
bad=0                                        # opinions
for _ in range(2000):
    n=2*R.randint(2,5);A=g.random((n,n));A=A+A.T
    for _ in range(3000):
        d=1/np.sqrt(A.sum(1));A=A*d[:,None]*d
        if abs(A.sum(1)-1).max()<1e-13:break
    x=g.random(n);y=A@x;s=sorted(abs(np.linalg.eigvalsh(A)))[-2]
    bad+=abs(y.sum()-x.sum())>1e-9;bad+=((y-y.mean())**2).sum()>s*s*((x-x.mean())**2).sum()+1e-9
print('opinions: violations',bad)
def camps(e,s,n=10):
    W=np.block([[np.full((n,n),(1-e)/n),np.full((n,n),e/n)],[np.full((n,n),e/n),np.full((n,n),(1-e)/n)]]);x0=np.r_[g.random(n)+1,g.random(n)];x=x0
    for _ in range(3000):x=s*x0+(1-s)*W@x
    return (x[:n].mean()-x[n:].mean())/(x0[:n].mean()-x0[n:].mean())
print('camps',[(e,round(camps(e,.2),4),round(.2/(.2+2*e*.8),4)) for e in(.05,.15)])
u=r=0.;                                      # getting used
for t in range(400):r=.7*r+.3*t;u=t+1-r
print('treadmill g=1, a=.3:',round(u,6),'1/a',round(1/.3,6),'factor 13:',round((1-.96*.5)/(1-.96),3))
bad=0                                        # care
for _ in range(20000):
    k=6;Y=[R.randint(0,30) for _ in range(k)];D=sorted(R.sample(range(-40,40),k),reverse=True)
    arg=lambda v:{i for i in range(k) if v[i]==max(v)};a=arg(Y);c=arg([y+d for y,d in zip(Y,D)]);o=arg([y-d for y,d in zip(Y,D)])
    bad+=max(c)>min(a) or min(o)<max(a);K2=[D[0]-d for d in D];bad+=arg([y+d+z for y,d,z in zip(Y,D,K2)])!=a
print('care: violations',bad)
bad=0                                        # pay that is seen
for _ in range(20000):
    N=R.randint(1,50);w=Fr(R.randint(0,20));v=w+R.randint(1,30);a=Fr(R.randint(0,500),10);bad+=(N*(v-a)>=(N-1)*(v-w))!=(a<=w+(v-w)/N)
print('pay: violations',bad)
bad=0                                        # fear
for _ in range(3000):
    th=np.sort(g.random(12)*1.5);H=lambda x:(th<x).mean();e=R.random()*.3;x=e
    for _ in range(200):x=e+(1-e)*H(x)
    et=max((k+1)/12/t for k,t in enumerate(th));bad+=abs(x-(e+(1-e)*H(x)))>1e-12
    if (1-e)*et<1:bad+=x>e/(1-(1-e)*et)+1e-9
    th2=th+.1;y=e
    for _ in range(200):y=e+(1-e)*(th2<y).mean()
    bad+=y>x+1e-12
print('fear: violations',bad)
bad=0                                        # revenge
for _ in range(3000):
    s1,s2=R.random(),R.random();m1,m2=1+R.random(),1+R.random();rho=s1*s2*m1*m2;x=1.;tot=0;y=x
    if rho>.97:continue
    for k in range(4000):tot+=y;y*=(s2*m2 if k%2==0 else s1*m1)
    bad+=abs(tot-(1+s2*m2)/(1-rho))>1e-6*tot
print('revenge: violations',bad,'1/1.38 =',round(1/1.38,4))
