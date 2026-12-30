# Checks of the results added on 30 December 2026: 61.4, 62.3, 64 (limits that remember), 67 (tenders with memory, audits), 70.76
import math,itertools,random
from fractions import Fraction as Fr
import numpy as np
R=random.Random(7);rg=np.random.default_rng(7)
# best whole amount in a pool
def best(A,B,C,G):
    if A<=B:return 0
    q=(A-math.isqrt(A*B))//C;o=0          # neighbours of m*, taken generously around the integer root
    ms=(A-math.sqrt(A*B))/C
    for m in {math.floor(ms),math.ceil(ms)}:
        if m>=0 and m*C<A:o=max(o,(m-Fr(B*m,A-C*m)).__floor__()-G)
    return o
bad=N=0
for _ in range(4000):
    C=R.randint(1,9);B=R.randint(1,400);A=R.randint(1,900);G=R.randint(0,3)
    X=max(0,(A-B)//C+2)                     # beyond this x the payout is below x
    t=max([0]+[A*x//(B+C*x)-x-G for x in range(1,X+1)]);N+=1;bad+=t!=best(A,B,C,G)
print('pool: cases',N,'different from enumeration',bad)
# gains with errors: least term of (1.1) moves between min and max
bad=0
for _ in range(20000):
    n=R.randint(2,5);g=[R.randint(-9,9) for _ in range(n)];e=[R.randint(-5,5) for _ in range(n)]
    S=[T for z in range(1,n+1) for T in itertools.combinations(range(n),z)];k={T:R.randint(0,9) for T in S};k[tuple(range(n))]=0
    f=lambda v:min(Fr(sum(v[i] for i in T)+k[T],len(T)) for T in S)
    d=f(g)-f([a-b for a,b in zip(g,e)]);bad+=not(min(e)<=d<=max(e))
print('errors in gains: violations',bad)
# limits that remember: no self-financed schedule beats the greedy one in any pile
bad=N=0
for _ in range(20000):
    H=R.randint(2,8);a=Fr(R.randint(1,9));P=Fr(R.randint(1,9),R.randint(1,9));xi=Fr(R.randint(0,4),4);s=Fr(R.randint(0,3));Q=Fr(R.randint(0,40),10)
    A=1+(1-xi)*P/a;gz=[min(Fr(1),Q/a)]
    for t in range(H-1):gz.append(min(Fr(1),A*gz[-1]+s/a))
    z=[];q=Q;c=Fr(0)
    for t in range(H):
        y=min(1-c,q/a)*Fr(R.randint(0,4),4);c+=y;q-=a*y;z.append(c);q+=s+(1-xi)*P*c   # any share of the money is used
    K=[R.randint(0,4) for _ in range(H)];de=[R.randint(0,4) for _ in range(H)]
    for t in range(H):
        N+=1;bad+=sum(K[t-u]*de[u]*(gz[u]-z[u]) for u in range(t+1))<0
print('limits that remember: piles',N,'greedy worse',bad)
# tenders in which winning changes later costs: exhaustive plans of one firm and of a pair against truth
def play(plan,seq,n,F,Lam,eta,de,rho):
    c=[2]*n;tot=[Fr(0)]*n
    for t in range(len(seq)):
        rep=[c[k]+plan.get((k,t),0) for k in range(n)];rep=[min(4,max(0,r)) for r in rep]
        w=min(range(n),key=lambda k:(rep[k],(k+seq[t])%n))
        for k in range(n):
            u=rho[rep[k]]-(1+Lam+eta)*abs(rep[k]-c[k])-(F if rep[k]!=c[k] else 0)
            if k==w:u+=rep[k]-c[k]
            tot[k]+=de**t*u
        c=[max(0,min(4,c[k]+(-1 if k==w else 1))) for k in range(n)]
    return tot
bad=N=0;bad0=0
for _ in range(400):
    n=2;T=3;seq=[R.randint(0,1) for _ in range(T)];rho=[Fr(x) for x in sorted((R.randint(0,4) for _ in range(5)),reverse=True)]
    Lam=max(rho[i]-rho[i+1] for i in range(4));de=Fr(R.randint(1,9),10);Rr=rho[0]-rho[4];F=n*de/(1-de)*Rr+Fr(1,100);eta=Fr(1,10)
    tr=play({},seq,n,F,Lam,eta,de,rho);tr0=play({},seq,n,0,Lam,eta,de,rho)
    ks=[(k,t) for k in range(n) for t in range(T)]
    for v in itertools.product((-1,0,1),repeat=len(ks)):
        if not any(v):continue
        pl=dict(zip(ks,v));N+=1;x=play(pl,seq,n,F,Lam,eta,de,rho);bad+=sum(x)>sum(tr)
        bad0+=sum(play(pl,seq,n,0,Lam,eta,de,rho))>sum(tr0) if N%5==0 else 0
print('tenders with memory: joint plans',N,'better than truth',bad,'| without the fixed fine, one plan in five tried:',bad0)
# audits
for m in (9,99):
    for nm,f in (('normal',rg.normal),('exponential',rg.exponential),('two values',lambda size:rg.integers(0,2,size)*1.0)):
        x=f(size=(40000,m+1));print('audits m',m,nm,'loses',round(float((x[:,0]<x[:,1:].min(1)).mean()),4),'bound',round(1/(m+1),4))
# worth of a repetition: exact comparison with the best decision
bad=N=0;pk=0
for _ in range(20000):
    a,P=sorted((Fr(R.randint(0,20),20),Fr(R.randint(0,20),20)))
    if a==P:continue
    G,L=Fr(R.randint(1,30)),Fr(R.randint(1,30));th=Fr(R.randint(0,40),40)
    v=lambda th:max(Fr(0),min((1-th)*(1-a)*L-th*(1-P)*G,th*P*G-(1-th)*a*L))
    vals=[Fr(0),th*G-(1-th)*L];s=th*P*G-(1-th)*a*L;fl=th*(1-P)*G-(1-th)*(1-a)*L
    true=max(s,Fr(0))+max(fl,Fr(0))-max(vals);N+=1;bad+=true!=v(th)
    pk+=v(th)>(P-a)*G*L/(G+L) or v(L/(G+L))!=(P-a)*G*L/(G+L)
print('repetitions: cases',N,'different',bad,'peak wrong',pk)
print('numbers: 75000 dollars =',75000*1335.4/1e6,'million won; thousand =',75e6*1335.4/1e12,'trillion; share',75e6*1335.4/39.4e12)
print('transplant',-171+1577+1731,'ten thousand won; care',[round(x*12*1e4/1e6,3) for x in (1.277,.892,.682)],'clinics',.7892/10,95/80-1)
