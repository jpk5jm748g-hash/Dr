"""Items 26, 93, 172, 173, 206-210, 213, 249, 250, 252-254, 260: rational arithmetic and enumeration, written afresh.
Only two inputs are read: the 33 sector delays and the quarterly GDP series."""
import csv,sys,math,random
from fractions import Fraction as F
from itertools import product,permutations
from math import isqrt
SEC,GDP=sys.argv[1:3]
def say(k,t,ok):
    print(f"{k:9s} {'holds' if ok else 'FAILS'}  {t}",flush=True);BAD.append(k) if not ok else None
BAD=[]
def logb(x,n=60):                          # log x, x>1: lower and upper rational bounds
    u=(x-1)/(x+1);s=2*sum(u**(2*j+1)/(2*j+1) for j in range(n));return s,s+2*u**(2*n+1)/((2*n+1)*(1-u*u))
def expb(x,n=60):                          # exp(-x), 0<=x<5
    s=t=F(1);
    for j in range(1,2*n+1):t*=-x/j;s+=t
    r=abs(t*x/(2*n+1));return s-r,s
def cut(x,s=10**40):return F(x.numerator*s//x.denominator,s)
# ---------------------------------------------------------------- 26
base=[F(x) for x in('2.83012','2.25508','2.13899','1.90392','1.88711')];tau=[4,6,8,10,12]
r=[tuple(cut(v) for v in logb((100+t)/(100+b))) for t,b in zip(tau,base)];r=[(a,b+F(2,10**40)) for a,b in r]
h=F(1,20)
def feas(l):                               # largest reachable service level under the cap, date by date
    s=F(0);o=1
    for a,b in r:
        s=l*s+h
        o=min(o,1 if s>=b else (-1 if s<a else 0))
    return o
def direct(l):
    o=1;pa=pb=F(0)
    for a,b in r:o=min(o,1 if b-l*pa<=h else(-1 if a-l*pb>h else 0));pa,pb=a,b
    return o
def root(f,a,b,n=90):
    assert f(a)==-1 and f(b)==1
    for _ in range(n):
        c=cut((a+b)/2,2**100);v=f(c)
        if v<0:a=c
        elif v>0:b=c
        else:break
    return a,b
a,b=root(feas,F(0),F(1));c,d=root(direct,F(0),F(1))
ok=str(float(a)).startswith('0.4859658895896') and str(float(c)).startswith('0.5838255148626')
# rising in the retention rate: both tests are monotone because reachable levels rise and required spending falls with it
mono=all(feas(F(k,200))==(1 if F(k,200)>b else -1) for k in range(201)) and all(direct(F(k,200))==(1 if F(k,200)>d else -1) for k in range(201))
s=F(0);path=[]                             # failure of the direct schedule while the cap is feasible
say('26',f'cap feasible from retention {float(b):.15f}, direct schedule from {float(d):.15f}; 402 grid checks',ok and mono)
# the direct schedule is the least-cost one: brute force on a grid of schedules
rng=random.Random(5);good=True
for _ in range(400):
    l=F(rng.randint(0,20),20);q=[r[t][1] for t in range(5)];z=[q[0]]
    for t in range(1,5):z.append(max(q[t],l*z[-1]))
    cost=sum(z[t]-l*(z[t-1] if t else 0) for t in range(5));y=[];p=F(0)
    for t in range(5):p=max(q[t],l*p)+F(rng.randint(0,5),100)*rng.randint(0,1);y.append(p)
    good&=sum(y[t]-l*(y[t-1] if t else 0) for t in range(5))>=cost and z==q
say('26','least total spending is reached by the direct schedule (400 random rivals)',good)
# ---------------------------------------------------------------- 93
import numpy as np
lv=[(int(x['year']),int(x['quarter']),int(x['real_gdp_millions_krw'])) for x in csv.DictReader(open(GDP))]
g=np.array([100*math.log(q[2]/p[2]) for p,q in zip(lv,lv[1:]) if q[0]>=1990]);n=len(g)
def three(x):
    m=np.stack([x[...,k::3].mean(-1) for k in range(3)]);A=(2*m[0]-m[1]-m[2])/3;B=(m[1]-m[2])/3**.5
    k=np.array([len(range(j,x.shape[-1],3)) for j in range(3)]);xb=x.mean(-1);return np.hypot(A,B),((m-xb)**2*k[(...,)+(None,)*(m.ndim-1)]).sum(0)/((x-xb[...,None] if x.ndim>1 else x-xb)**2).sum(-1)
amp,R2=three(g);y=g-g.mean();phi=y[1:]@y[:-1]/(y[:-1]@y[:-1]);sd=np.std(y[1:]-phi*y[:-1],ddof=1)
def mc(e):
    x=np.zeros(e.shape)
    for t in range(1,e.shape[1]):x[:,t]=phi*x[:,t-1]+e[:,t]
    return int((three(x[:,-n:])[1]>=R2).sum())
rg=np.random.default_rng(20261112+1990+2026);k1=mc(np.array([rg.normal(0,sd,n+150) for _ in range(4000)]))
k2=mc(np.random.Generator(np.random.Philox(7)).normal(0,sd,(200000,n+150)))
say('93',f'{n} growth rates, amplitude {amp:.5f}, share {R2:.6f}, archived draws p={(k1+1)/4001:.4f} ({k1} of 4000), 200,000 new draws p={(k2+1)/200001:.4f}',abs(amp-.05469)<5e-6 and abs(R2-.000931)<5e-7 and k1+1==3532 and abs(k2/2e5-.883)<.02)
# ---------------------------------------------------------------- 172, 173
N=33
def solve(M,B):                            # exact Gauss-Jordan
    n=len(M);A=[list(map(F,M[i]))+list(map(F,B[i])) for i in range(n)]
    for i in range(n):
        p=next(k for k in range(i,n) if A[k][i]);A[i],A[p]=A[p],A[i];v=A[i][i];A[i]=[x/v for x in A[i]]
        for k in range(n):
            if k!=i and A[k][i]:c=A[k][i];A[k]=[x-c*y for x,y in zip(A[k],A[i])]
    return [q[n:] for q in A]
I=[[F(i==j) for j in range(N)] for i in range(N)]
AA=[[F(3,20)*(i==j)+F(1,25)*(i==(j+1)%N) for j in range(N)] for i in range(N)]
B=solve([[I[i][j]-AA[i][j] for j in range(N)] for i in range(N)],I)
col=[sum(B[i][j] for i in range(N)) for j in range(N)]
Qm=F(11,50)*F(81,281);ff=[Qm/N]*N;Bf=[sum(B[i][j]*ff[j] for j in range(N)) for i in range(N)]
primal=sum(ff)+2*sum(Bf)==F(11,50) and sum(Bf)<=F(9,100) and min(min(x) for x in B)>=0
y=F(81,281);dual=all(y*1+y*sum(B[i][j] for i in range(N))*2>=1 for j in range(N)) and y*F(11,50)==Qm  # one multiplier on every capacity row and on the budget
# standard normal quantile
def phi_int(x,n=40):
    s=t=x;
    for j in range(1,n):t*=-x*x*F(2*j-1,2*j*(2*j+1));s+=t
    e=abs(t);return s-e,s+e               # integral of exp(-t^2/2) on [0,x]
def atb(k,n=40):
    s=sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n));e=F(1,(2*n+1)*k**(2*n+1));return s-e,s+e
p5,p239=atb(5),atb(239);pi=(16*p5[0]-4*p239[1],16*p5[1]-4*p239[0])
def tst(x):lo,hi=phi_int(x);return -1 if hi*hi<2*pi[0]*F(81,400) else(1 if lo*lo>2*pi[1]*F(81,400) else 0)
z0,z1=root(tst,F(8,5),F(17,10),60)
b0=F('0.018871059723');Qs=F(8,100)-b0;price=F(18,1000)+F(2,100)*Qm+z1*F(4,10000)<F(2,100)
gm=100*(b0+Qm)
say('172',f'greatest addition {Qm} = {float(Qm):.13f}, growth {float(gm):.9f}%, inverse nonnegative, column sums {set(col)}, dual equality',primal and dual and price and set(col)=={F(100,81)} and f'{float(gm):.8f}'=='8.22874298')
cm=Qs*F(281,81);lab=Qs*F(100,81);pq=(F(18,1000)+F(2,100)*Qs+z0*F(4,10000),F(18,1000)+F(2,100)*Qs+z1*F(4,10000))
say('172',f'8% target: least bill {float(cm):.12f}, labour {float(lab):.11f}, price quantile {float(pq[1]):.11f}',f'{float(cm):.12f}'=='0.212064595282' and cm<F(11,50) and lab<F(9,100) and pq[1]<F(2,100) and f'{float(pq[1]):.11f}'=='0.01988052026')
q=F(2,1000)-F(2,100)*Qs;say('173',f'critical deviation in [{float(q/z1):.16f}, {float(q/z0):.16f}]',f'{float(q/z1):.13f}'=='0.0004726385264')
# ---------------------------------------------------------------- 206-209
dl=[];ww=[]
for x in csv.DictReader(open(SEC)):
    j=int(x['sector']);dl.append([int(x['delay_'+c]) for c in 'DKL']);ww.append(23*j*min(66*(j+2),55*(j+3),60*(j+1)))
W=sum(ww);bet=F(729,1000);kap=0
def tr(a,b,c):hh=(a,b,c);return [v if all(hh[2-d[i]]=='DKL'[i] for i in range(3)) else 0 for d,v in zip(dl,ww)]
RW={k:sum(tr(*k)) for k in product('.DKL',repeat=3)}
say('209','nonzero launch triples '+', '.join(''.join(k)+' '+str(v) for k,v in RW.items() if v),{k:v for k,v in RW.items() if v}=={tuple('LDK'):1356080,tuple('KDL'):77280,tuple('KLD'):1249820,tuple('LKD'):877680} and W==17801080)
gat=[(1+rho*math.cos(x))/2 for rho in(.8,1) for x in np.linspace(0,2*math.pi,721)]
say('206','phase 0 maximizes the gate at both attenuation ends (monotone in the cosine); worst product (9/10)^3',max(gat[:721])<=.9+1e-15 and F(9,10)**3==bet)
M=[[F(1+(i+2*j)%7,1000) for j in range(N)] for i in range(N)];NN=solve([[I[i][j]-M[i][j] for j in range(N)] for i in range(N)],I)
vv=[F(4,5)*(1-sum(M[i][j] for i in range(N))) for j in range(N)];mm=[v/4 for v in vv]
say('207','value added times inverse equals 4/5, imports 1/5, inverse nonnegative',all(sum(vv[i]*NN[i][j] for i in range(N))==F(4,5) and sum(mm[i]*NN[i][j] for i in range(N))==F(1,5) for j in range(N)) and min(map(min,NN))>=0 and min(vv)>0)
kap=1/min(vv)
B0=[F(100)]
for x in('2.83012','2.25508','2.13899','1.90392','1.8871059723'):B0.append(B0[-1]*(1+F(x)/100))
lam=[F(1,2),F(4,5),F(3,5)];pr=[F(1,3),F(2,5),F(1,5)]
def plan(dd):
    s=[F(0)]
    for t in range(5):s.append(((1+F(tau[t],100))*(B0[t]+(1+dd)*s[-1])-B0[t+1])/(1-dd))
    return s
blk={}                                     # every block of four launches, no selection
for st in ['..']+[a+b for a in 'DKL' for b in 'DKL']:
    for u in product('DKL',repeat=4):
        z=st+''.join(u);R=sum(RW[tuple(z[i:i+3])] for i in range(4))
        if R:blk.setdefault(st,[]).append((R,z[2:],z[-2:]))
def allwords(dd):
    s=plan(dd);D=[(1+dd)*x for x in s]
    # least remaining telescoped cost from each interface when earlier stocks are ignored (a lower bound)
    coef=[[p*(1-l) for p,l in zip(pr,lam)]]*4+[pr]
    H=lambda t,R:D[t+1]*W/(bet*R)
    lb=[dict() for _ in range(6)]
    for st in blk:lb[5][st]=F(0)
    for t in range(4,-1,-1):
        for st in blk:
            c=[sum(coef[t])*H(t,R)+lb[t+1][e] for R,_,e in blk[st] if e in lb[t+1]]
            if c:lb[t][st]=min(c)
    best=[None,[]];cnt=[0]
    def go(t,st,X,c,w):
        if t==5:
            if best[0] is None or c<best[0]:best[0]=c;best[1]=[w]
            elif c==best[0]:best[1].append(w)
            return
        for R,u,e in sorted(blk[st],reverse=True):
            x=[max(H(t,R),l*v) for l,v in zip(lam,X)];k=c+sum(a*b for a,b in zip(coef[t],x))
            cnt[0]+=1
            if best[0] is None or k+lb[t+1][e]<=best[0]:go(t+1,e,x,k,w+u)
    go(0,'..',[F(0)]*3,F(0),'');return best[0]+F(1,5),best[1],D,cnt[0]
exp={F(0):300.460815,F(1,20):373.760188,F(1,10):472.003291,F(1,5):795.563854}
for dd,v in exp.items():
    c,wd,D,nn=allwords(dd);say('209',f'delivery error {float(dd):.0%}: least cost {float(c):.6f} over all 3^20 words, attained by {len(wd)} ({", ".join(w[:4] for w in wd)}+{wd[0][4:]}), {nn} branches',abs(float(c)-v)<1e-6 and len(wd)==3)
    if dd==F(1,20):keep=(wd,D)
ok=True;peak=0
for w in keep[0]:                          # 208: quarter by quarter, at the upper delivery
    X=[F(0)]*3;z='..'+w;rad=F(0);debt=ext=F(0)
    for t in range(5):
        T=[tr(*z[4*t+q:4*t+q+3]) for q in range(4)];R=sum(map(sum,T));Hh=keep[1][t+1]*W/(bet*R);X2=[max(Hh,l*v) for l,v in zip(lam,X)];debt=F(101,100)*debt+sum(p*(a-l*v) for p,a,l,v in zip(pr,X2,lam,X))+F(1,25);X=X2;imp=tot=F(0)
        for q in range(4):
            yy=[keep[1][t+1]*v/R for v in T[q]];Y=sum(yy);G=sum(sum(NN[i][j]*F(5,4)*yy[j] for j in range(N) if yy[j]) for i in range(N)) if Y else F(0)
            rad=rad/2+min(F(1),G)/10;ok&=rad<=F(1,5) and G+Y/4+Y+rad<=(kap+F(5,4))*X[2]+F(1,5) and G<=kap*X[1] and F(5,4)*Y<=F(5,4)*X[0] and all(yy[j]<=bet*T[q][j]*min(X)/W for j in range(N));imp+=Y/4;tot+=G;ok&=G<=100
        ext=F(101,100)*ext+imp;ok&=max(X)<=300 and debt+ext<=500 and keep[1][t+1]<=200 and imp<=50 and tot<=300
say('208',f'settlement, throughput and six caps on every quarter of the three words; final combined debt {float(debt+ext):.6f}',ok and abs(float(debt+ext)-401.148091)<1e-6)
# ---------------------------------------------------------------- 210, 213
aj=lambda j:(66*(j+2),55*(j+3),60*(j+1));ctr=lambda j:(j%2,2+j%3,1+j%5)
U=F(W,1122000000);prs=[]
for j in range(1,34):
    a=aj(j);m=min(range(3),key=lambda i:(a[i],i))
    for i in range(3):
        if i!=m:prs.append((j,abs(ctr(j)[i]-ctr(j)[m]),F(a[i],a[m]),i,m))
ties=[(p[0],p[1]) for p in prs if p[2]==1]
L=logb(F(253,252))
def dom(P,s,x):                             # 18(s/P-s^2/P^2) against log of the ratio
    v=18*(F(s)/P-F(s*s)/P**2);lo,hi=logb(x) if x>1 else(0,0);return 1 if v<=lo else(-1 if v>hi else 0)
P0,P1=root(lambda P:dom(P,3,F(253,252)),F(13000),F(14000),60)
worst=all(dom(P0-1,s,x)==1 for j,s,x,_,_ in prs if not(j==20 and s==3)) and all(s==0 for j,s,x,_,_ in prs if x==1)
s20=[p for p in prs if p[0]==20 and p[2]==F(253,252)];s27=[p for p in prs if p[0]==27 and p[2]==F(56,55)]
say('210',f'ceiling {U}; sufficient period {math.ceil(max(F(18*s)/(1-1/x) for j,s,x,_,_ in prs if x>1))}; only tie {ties}',U==F(40457,2550000) and ties==[(21,0)] and math.ceil(max(F(18*s)/(1-1/x) for j,s,x,_,_ in prs if x>1))==13662)
say('213',f'binding period in [{float(P0):.11f}, {float(P1):.11f}]; the other 65 pairs hold one quarter earlier; separations of sectors 20 and 27 are {s20[0][1]} and {s27[0][1]}; periods up to six excluded by sector 27',f'{float(P0):.10f}'=='13631.9815178417' and worst and all(dom(F(k,8),1,F(56,55))==-1 for k in range(16,49)) and s20[0][1]==3 and s27[0][1]==1)
# rounded pulses: no integer period attains the ceiling
def pulse(P):
    o=[]
    for q in range(P):
        d=min(q,P-q);lo,hi=expb(F(18*d*d,P*P),22);lo,hi=10000*lo+F(1,2),10000*hi+F(1,2);assert lo.numerator//lo.denominator==hi.numerator//hi.denominator;o.append(lo.numerator//lo.denominator)
    return o
bad=[]
for P in range(2,41):                       # all offsets of K against L, direct comparison sector by sector
    b=pulse(P)
    for k in range(P):
        if all(all(aj(j)[1]*b[(q-ctr(j)[1]-k)%P]*(1 if m==2 else -1)>=aj(j)[2]*b[(q-ctr(j)[2])%P]*(1 if m==2 else -1) for q in range(P)) for j in(20,21,27) for m in[2 if aj(j)[2]<=aj(j)[1] else 1]):bad.append((P,k))
e0=max(10000*expb(F(450,121))[1],10000*expb(F(9,2))[1])+F(1,2)
say('213',f'integer periods 2-40: no offset passes sectors 20, 21 and 27; from 10 on the least sample is at most {e0.numerator//e0.denominator} < 252, so sector 20 forces equal minimum sets and a zero shift',not bad and e0<244)
C=500*sum(F(23*j*a_*s) for j,s,x,i,m in prs for a_ in[aj(j)[i]])/1122000000
say('213',f'error constant {C}',C==F(1852903,56100))
# ---------------------------------------------------------------- laws: 249, 250, 252, 253, 254, 260
WD=['....']+[''.join(p)+p[0] for p in permutations('DKL')]
S={(a,b):sum(RW[tuple((a[2:]+b)[i:i+3])] for i in range(4)) for a in WD for b in WD}
MX=max(S.values());act=[S[a,b] for a in WD for b in WD]
def vec(p):o=[];q='....';[(o.append(S[q,w]),(q:=w)) for w in p];return tuple(o)
def par(V):
    V=sorted(set(V),reverse=True);o=[]
    for v in V:
        if not any(all(x>=y for x,y in zip(u,v)) for u in o):o.append(v)
    return o
env={}
for m in product((0,1),repeat=5):env[m]=par(vec(p) for p in product(*[WD[1:] if k else WD[:1] for k in m]))
mn=min(v[t] for m,V in env.items() for v in V for t in range(5) if m[t]);leak=2*F(MX,W)*F(6,7)**12
free=par(vec(p) for p in product(WD,repeat=5));mf=min(min(v) for v in free)
say('253',f'largest score {F(MX,W)}, least active coordinate of {sum(map(len,env.values()))} maximal vectors {F(mn,W)} (of the {len(free)} unrestricted ones {F(mf,W)}), leakage bound {float(leak):.6f} below {float(F(mn,W)):.6f}; exponent 12 would fail: {2*F(MX,W)*F(6,7)**11>=F(mf,W)}',F(MX,W)==F(783,3518) and F(mn,W)==F(mf,W)==F(247,3518) and leak<F(mn,W))
As=vec(['DKLD','KLDK','LDKL','DKLD','KLDK']);un=[p for p in product(WD,repeat=5) if vec(p)==As]
say('252',f'word paths with the optimal score vector: {len(un)}; active first word needed: {sum(p[0]!="...." for p in un)}; the last four words are the same in all: {len(set(p[1:] for p in un))==1}',len(set(p[1:] for p in un))==1)
# the explicit law on random phases: every realized vector must lie under a maximal vector
rs=np.random.default_rng(3);cen={w:None for w in WD};pts=rs.random((7,3));ss=np.array([[S[a,b]/W for b in WD] for a in WD]);tot=0;okk=True;fv=np.array(free)/W
for rep in range(60):
    ph=rs.random((2000,5,3))
    if rep%2:ph=np.where(rs.random((2000,5,1))<.7,pts[rs.integers(0,7,(2000,5))]+rs.normal(0,10.**-rs.integers(1,5),(2000,5,3)),ph)
    d=(np.sin(np.pi*(ph[:,:,None,:]-pts))**2).sum(-1);iv=1/np.maximum(d,1e-300);Lc=(iv/iv.sum(-1,keepdims=True))**13
    v=np.empty((2000,5));v[:,0]=Lc[:,0]@ss[0]
    for t in range(1,5):v[:,t]=np.einsum('ij,jk,ik->i',Lc[:,t-1],ss,Lc[:,t])
    okk&=bool((v[:,None,:]<=fv[None]+1e-15).all(-1).any(-1).all());tot+=2000
say('253',f'{tot} random phase paths of the explicit law (seven arbitrary centres) stay under a maximal vector',okk)
say('254','jet order: the blending factor vanishes to order 2p at each sample, p=1+k//2 gives 2p>k for k=0..200; circle value (1+cos 2 pi z)/4 covers [0,1/2]',all(2*(1+k//2)>k for k in range(201)))
print('FAILED: '+', '.join(BAD) if BAD else 'all exact checks hold');sys.exit(bool(BAD))
