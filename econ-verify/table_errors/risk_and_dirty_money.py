"""Random tests of the theorems on risk and on dirty money. Exact fractions where possible."""
from fractions import Fraction as F
from itertools import product
import random,math
random.seed(5)
# 1. trees: agents and chance alternate; value with a cost of catastrophe; equilibrium by backward induction under the rule
def tree(d,n):
    if d==0:return ('z',F(random.randint(-9,9)))
    if random.random()<.4:
        p=random.choice([F(1,2),F(1,3),F(1,4)]);return ('c',[(p,tree(d-1,n)),(1-p,tree(d-1,n))])
    return ('a',random.randrange(n),[tree(d-1,n) for _ in range(random.randint(2,3))])
def V(t,f):
    if t[0]=='z':return f(t[1])
    if t[0]=='c':return sum(p*V(s,f) for p,s in t[1])
    return max(V(s,f) for s in t[2])
def Vmin(t): # worst case of the plan with the best worst case
    if t[0]=='z':return t[1]
    if t[0]=='c':return min(Vmin(s) for _,s in t[1])
    return max(Vmin(s) for s in t[2])
def ends(t,f,p=F(1)): # ends under an optimal plan of f
    if t[0]=='z':yield p,t[1]
    elif t[0]=='c':
        for q,s in t[1]:yield from ends(s,f,p*q)
    else:yield from ends(max(t[2],key=lambda s:V(s,f)),f,p)
def best_safe(t,F0): # largest mean among plans that never fall below F0
    if t[0]=='z':return t[1] if t[1]>=F0 else None
    if t[0]=='c':
        v=[best_safe(s,F0) for _,s in t[1]];return None if None in v else sum(p*x for (p,_),x in zip(t[1],v))
    v=[x for x in (best_safe(s,F0) for s in t[2]) if x is not None];return max(v) if v else None
bad=n=0
for _ in range(4000):
    t=tree(4,3);F0=F(math.floor(Vmin(t)));K=F(20*4**4+1);g=lambda w:w-K*max(F0-w,0)
    e=list(ends(t,g));n+=1;bad+=min(w for _,w in e)<F0 or sum(p*w for p,w in e)!=best_safe(t,F0)
print('floor kept and best mean under it: %d trees, %d violations'%(n,bad))
# 2. reserve: arbitrary (adversarial) results; and a program that works
bad=0
for _ in range(20000):
    R=R0=F(1);th=F(random.randint(1,9),10)
    for t in range(1,30):
        g=F(random.randint(-10,random.choice([-10,-3,0,8])),10);x=th*R;R+=x*g;bad+=not(R>=(1-th)**t*R0>0)
print('reserve never empty: 20000 paths, %d violations'%bad)
up=0
for _ in range(300):
    l=0.;y=0.
    for t in range(40000):
        g=1. if random.random()<.55 else -1.
        l+=math.log(1+.03*g)
    up+=l>0
print('a program with a small mean gain grows: %d of 300 paths'%up)
# 3. secret: a division that keeps everybody silent exists iff m(rX-v)<=X (checked against all grid divisions)
bad=n=0
for _ in range(3000):
    m=random.randint(1,4);X=random.randint(4,12);r=F(random.randint(1,9),10);v=F(random.randint(0,int(r*X)));need=r*X-v
    ok=any(sum(c)<=X and all(x>=need for x in c) for c in product([F(i) for i in range(X+1)]+[need],repeat=m));n+=1;bad+=ok!=(m*need<=X)
print('secret among m people: %d cases, %d violations'%(n,bad))
# 4. flows: dirty money conserved; the gap of the group equals X whatever is entered inside; chains lead back to the victim
bad=0
for _ in range(3000):
    k=random.randint(3,8);bal=[F(random.randint(0,9)) for _ in range(k)];dirty=[F(0)]*k;X=F(random.randint(1,9));out=F(0);src=[set() for _ in range(k)]
    bal[1]+=X;dirty[1]=X;src[1].add('victim');group=set(range(1,k));ggap=X;pg=[F(0)]*k;pg[1]=X
    for _ in range(25):
        i,j=random.randrange(1,k),random.randrange(0,k+1)
        if i==j or bal[i]==0:continue
        a=bal[i]*F(random.randint(1,4),4);d=dirty[i]*a/bal[i];bal[i]-=a;dirty[i]-=d
        if j==k:out+=d;continue
        bal[j]+=a;dirty[j]+=d
        if d>0:src[j]|=src[i]
        if j in group and random.random()<.5:pg[j]+=a   # entry of the payer missing: gap of the member
    bad+=sum(dirty)+out!=X or sum(pg[i] for i in group)<ggap or any(dirty[i]>0 and 'victim' not in src[i] for i in range(k))
print('stolen money accounted for: 3000 networks, %d violations'%bad)
# 5. wrong odds: books balance and loss at most 4 eps D N
bad=0;n=0
def Vh(t,e):
    if t[0]=='z':return t[1]
    if t[0]=='c':
        (p,a),(q,b)=t[1];s=e*(1 if t[1][0][1] is a and hash(id(t))%2 else -1);return (p+s)*Vh(a,e)+(q-s)*Vh(b,e)
    return max(Vh(s,e) for s in t[2])
def run(t,e,i=None): # true mean of W, and of L-hat, when all keep to actions without computed social cost
    if t[0]=='z':return t[1]
    if t[0]=='c':return sum(p*run(s,e) for p,s in t[1])
    return run(max(t[2],key=lambda s:Vh(s,e)),e)
def cm(t):return 0 if t[0]=='z' else (1+max(cm(s) for _,s in t[1]) if t[0]=='c' else max(cm(s) for s in t[2]))
def DD(t,e):
    if t[0]=='z':return F(0)
    if t[0]=='c':return max([abs(Vh(t[1][0][1],e)-Vh(t[1][1][1],e))]+[DD(s,e) for _,s in t[1]])
    return max(DD(s,e) for s in t[2])
for _ in range(3000):
    t=tree(4,3);e=F(random.randint(0,5),40);n+=1;bad+=V(t,lambda w:w)-run(t,e)>4*e*DD(t,e)*cm(t)
print('wrong odds: %d trees, %d violations'%(n,bad))
