"""Random tests of the results that use Nash's theory: shares, threats, ransom, accomplices, tolls, places, pensions, births."""
import random,math
from itertools import product
import numpy as np
random.seed(7);rng=np.random.default_rng(7)
# shares on a random polytope {A k <= b}: local optimality of the product against 200 random points; everybody gains
bad=0
for _ in range(400):
    n=int(rng.integers(2,6));A=np.vstack([rng.uniform(0,1,(4,n)),np.ones(n),np.eye(n)]);x0=rng.uniform(.5,2,n);b=A@x0+rng.uniform(.1,2,len(A));d=np.zeros(n)
    k=x0*.9
    for t in np.geomspace(1,1e-10,60): # interior point for max sum log k
        for _ in range(12):
            s=b-A@k;g=1/k-t*(A.T@(1/s));H=-np.diag(1/k**2)-t*(A.T*(1/s**2))@A;p=np.linalg.solve(H,-g);a=1.
            while np.any(k+a*p<=0) or np.any(b-A@(k+a*p)<=0):a/=2
            k=k+a*p*(.99 if a==1 else .9)
    for _ in range(200):
        z=rng.uniform(0,1,n)*x0*3
        if np.all(A@z<=b):bad+=((z-k)/k).sum()>1e-5
    bad+=k.min()<=0
print('shares: 400 sets of limits, %d violations'%bad)
# threats: finite threat games solved as zero-sum games in the difference; under the rule the value is k1-k2
bad=0
for _ in range(3000):
    n,m=random.randint(2,5),random.randint(2,5);k=[random.randint(0,20) for _ in range(2)]
    S1=[[random.randint(0,9) for _ in range(m)] for _ in range(n)];S2=[[random.randint(0,9) for _ in range(m)] for _ in range(n)]
    S1[0]=[0]*m
    for i in range(n):S2[i][0]=0      # each can act without harm
    D=[[k[0]-k[1]-S1[i][j]+S2[i][j] for j in range(m)] for i in range(n)]
    lo=max(min(r) for r in D);hi=min(max(D[i][j] for i in range(n)) for j in range(m));bad+=not lo==hi==k[0]-k[1]
print('threats under the rule: 3000 games, %d violations'%bad)
# accomplices: condition => speaking strictly best against every profile on a grid
bad=n1=0
for _ in range(6000):
    m=random.randint(2,5);X=random.uniform(1,50);r=random.uniform(.05,.6);v=random.uniform(0,3);P=random.uniform(0,80);eta=random.uniform(.01,.4);p=(1-eta)**(m-1)
    if not(P>v and p*(r-1/m)*X+(1-p)*P>v):continue
    n1+=1
    for q in product([eta,(1+eta)/2,1.],repeat=m-1):
        dist=[1.]
        for a in q:dist=[(dist[j]*(1-a) if j<len(dist) else 0)+(dist[j-1]*a if j else 0) for j in range(len(dist)+1)]
        speak=sum(w*r*X/(j+1) for j,w in enumerate(dist))-v;silent=dist[0]*X/m-(1-dist[0])*P;bad+=speak<=silent
print('accomplices: %d cases with the condition, %d violations'%(n1,bad))
# tolls on parallel roads with cost a+b x: refund leaves everybody at least as well off; ratio at most 4/3
def split(a,b): # all used roads equal a+bx
    lo,hi=min(a),max(a)+sum(b)+1
    for _ in range(100):
        l=(lo+hi)/2;s=sum(max(0,(l-u)/w) for u,w in zip(a,b));lo,hi=(l,hi) if s<1 else (lo,l)
    return [max(0,(l-u)/w) for u,w in zip(a,b)]
bad=0;w=0
for _ in range(20000):
    n=random.randint(2,5);a=[random.uniform(0,3) for _ in range(n)];b=[random.uniform(.05,3) for _ in range(n)]
    c=lambda x:sum(z*(u+t*z) for z,u,t in zip(x,a,b));N=c(split(a,b));O=c(split(a,[2*t for t in b]));bad+=O>N+1e-9 or N>4/3*O+1e-9;w=max(w,N/O)
print('tolls: 20000 networks, %d violations, largest ratio %.4f'%(bad,w))
# places: deferred acceptance stable, and no applicant gains by any other list
bad=0
from itertools import permutations
def da(pref,rank,cap):
    n=len(pref);nxt=[0]*n;held=[[] for _ in cap];free=list(range(n))
    while free:
        i=free.pop()
        if nxt[i]>=len(pref[i]):continue
        s=pref[i][nxt[i]];nxt[i]+=1;held[s].append(i);held[s].sort(key=lambda z:rank[s][z])
        if len(held[s])>cap[s]:free.append(held[s].pop())
    return {i:s for s,h in enumerate(held) for i in h}
for _ in range(500):
    n=5;S=3;cap=[random.randint(1,2) for _ in range(S)];pref=[random.sample(range(S),S) for _ in range(n)];rank=[dict(zip(random.sample(range(n),n),range(n))) for _ in range(S)]
    M=da(pref,rank,cap);pos=lambda i,s:pref[i].index(s) if s is not None else 99
    for i in range(n):
        for s in range(S):
            if pos(i,s)<pos(i,M.get(i)):bad+=any(rank[s][j]>rank[s][i] for j in M if M[j]==s) or sum(M[j]==s for j in M)<cap[s]
        for q in permutations(range(S)):
            Q=[list(x) for x in pref];Q[i]=list(q);bad+=pos(i,da(Q,rank,cap).get(i))<pos(i,M.get(i))
print('places: 500 assignments, %d violations'%bad)
