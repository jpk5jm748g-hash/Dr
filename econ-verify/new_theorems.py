# Exact checks (rational numbers) of Theorems 68.9, 68.32, 68.34, 68.35 and Corollary 68.33. Finite cases only: these can refute, not prove.
import itertools,random
from fractions import Fraction as F
random.seed(68);R=lambda a,b:F(random.randint(a,b),random.randint(1,4))
bad=0
# 68.32: any demand table over a price grid, two sellers, reports; truth and price at cost must be the only best reply
n=0
for _ in range(300):
    P=[F(k,2) for k in range(0,9)];D={p:[F(random.randint(0,20)) for _ in (0,1)] for p in itertools.product(P,P)}
    Q=[F(random.randint(0,20)) for _ in (0,1)];c=[random.choice(P),random.choice(P)];z=F(1,100);eta=F(1,100)
    for k in (0,1):
        B=max(1,max(abs(d[k]-Q[k]) for d in D.values()))
        for o in P:
            for p in P:
                for r in P:
                    x=(p,o) if k==0 else (o,p);q=D[x][k]-Q[k]
                    g=p*q-c[k]*q-((p-r)*q+z*abs(p-r))-(1+eta)*B*abs(r-c[k]);n+=1
                    if (g>0) or ((g==0)!=(p==c[k]==r)):bad+=1
print('68.32 cases',n,'violations',bad)
# 68.33 and 68.10: arbitrary total W, order in the books; every pure equilibrium reaches max W, one exists, books balance
n=ne=b2=0
for _ in range(3000):
    m=random.choice([2,3]);X=[range(random.randint(2,3)) for _ in range(m)];W={x:F(random.randint(-9,9)) for x in itertools.product(*X)}
    Rk=lambda pre:max(v for x,v in W.items() if x[:len(pre)]==pre)
    s=lambda k,x:Rk(x[:k])-Rk(x[:k+1]);M=max(W.values());found=0
    for x in W:
        if M-W[x]!=sum(s(k,x) for k in range(m)):b2+=1
        if all(s(k,x)<=s(k,x[:k]+(a,)+x[k+1:]) for k in range(m) for a in X[k]):
            found+=1;ne+=1
            if W[x]!=M:b2+=1
    n+=1;b2+=found==0
print('68.33 games',n,'equilibria',ne,'violations',b2)
# 68.34: all draws
b3=0
for _ in range(2000):
    N=random.choice([2,4,6]);A=[R(-9,9) for _ in range(N)];E=[[R(0,5) if i!=j else 0 for j in range(N)] for i in range(N)];B=[R(0,30) for _ in range(N)];f=[R(0,30) for _ in range(N)]
    dr=list(itertools.combinations(range(N),N//2));EH=EG=F(0);own=[F(0)]*N
    for S in dr:
        O=[B[c]+(A[c] if c in S else 0)+sum(E[d][c] for d in S if d!=c) for c in range(N)]
        EH+=sum((O[c]-f[c])*(1 if c in S else -1) for c in range(N));EG+=sum(O)-sum(B)
        for c in range(N):own[c]+=f[c] if c in S else 2*O[c]-f[c]
    k=len(dr);EH/=k;EG/=k
    h=sum(A)/2-F(1,2*(N-1))*sum(map(sum,E));g=sum(A)/2+sum(map(sum,E))/2
    b3+=(EH!=h)+(EG!=g)+(EH>EG)+sum(own[c]/k<B[c] for c in range(N))
print('68.34 countries 2000 violations',b3)
# 68.9 with somebody who comes to the same situation twice and does not notice (own interest = total, so epsilon=0)
b4=0
for _ in range(100000):
    a,b,c=(F(random.randint(-9,9)) for _ in range(3))
    # x = probability of stopping: a*x + (1-x)*(b*x+c*(1-x))
    u=lambda x:a*x+(1-x)*(b*x+c*(1-x));q2=c-b;q1=a+b-2*c
    cand=[F(0),F(1)]+([-q1/(2*q2)] if q2 and 0<=-q1/(2*q2)<=1 else [])
    x=max(cand,key=u);V2=max(b,c);V1=max(a,V2);t=abs(b-c);w=1-x
    nu=(V1+w*V2)-max(a+w*b,V2+w*c)
    b4+= V1-u(x)>nu+2*t*(1+w)
print('68.9 forgetful decisions 100000 violations',b4)
assert not(bad or b2 or b3 or b4);print('no violation')
