"""Checks of the fourteen further fields (Theorems 69.71-69.74, 70.66-70.75)."""
import itertools,random,math,numpy as np
from z3 import *
bad=0
def P(n,h,c):
    global bad
    s=Solver();s.set('timeout',60000);s.add(*h,Not(c));r=s.check();print('PROVED      ' if r==unsat else 'NOT PROVED  ',n);bad+=r!=unsat
p,q,J,c,d,b,r,l,al,a,e,v,H,rh,x,y=Reals('p q J c d b r l al a e v H rh x y');C=c+d
pr=[0<=p,p<=1,0<=q,q<=1,J>0,c>0,d>0]
P('courts (i) own costs',pr,(Exists([x],And(x>p*J-c,x<q*J+d)))==((p-q)*J<C))
P('courts (i) loser pays',pr,(Exists([x],And(x>p*J-(1-p)*C,x<q*(J+C))))==((p-q)*(J+C)<C))
P('courts (i) harder',pr+[p>q,(p-q)*(J+C)<C],(p-q)*J<C)
P('courts (ii)',pr,(p*J-(1-p)*C>0)==(p*(J+C)>C))
P('hidden fee (iii) total',[0<al,al<1],al*(1-al)*a-(1-al)*(al*a-e)==(1-al)*e)
P('floods (iii)',[0<=r,r<=1,l>0],(r*l>b-(1-r)*l)==(b<l))
P('waste (i)',[H>0,rh>=0,c>0],And((v-c-H+If(rh<H,H-rh,0)>0)==(v>c+If(rh<H,rh,H))))
w0,w1,D=Reals('w0 w1 D');P('fish (iii)',[0<D,D<1,w0>0],(w0*(1-D)<=D*(w1-w0))==(D*w1>=w0))
up,um=Reals('up um');P('switch (ii)',[up>=0,um>=0,0<=e,e<=1],And((1-e)*up-e*um>=up-um,(1-e)*up-e*um>=0)==And(e*up<=(1-e)*um,e*um<=(1-e)*up))
print('not proved:',bad)
R=random.Random(2)
# courts, accidents: equilibria on a grid
worst=0
for _ in range(300):
    A=R.uniform(1,20);s,t,m=R.uniform(.2,2),R.uniform(.2,2),R.uniform(0,.5);g=np.linspace(0,6,241);X,Y=np.meshgrid(g,g,indexing='ij');L=A*np.exp(-s*X-t*Y)+m*(X+Y)**2*.01
    f1=X+L;f2=Y+L;ne=(f1<=f1.min(0,keepdims=True)+1e-12)&(f2<=f2.min(1,keepdims=True)+1e-12);tot=X+Y+L
    if ne.any():worst=max(worst,(tot[ne].max()-tot.min()))
print('accidents: largest excess of an equilibrium over the least total, grid step 0.025:',worst)
# organs: all graphs with up to 5, random with 6-7
def cov(n,E):
    out={frozenset()}
    def rec(i,used,E=E):
        out.add(frozenset(used))
        for k in range(i,len(E)):
            u,w=E[k]
            if u not in used and w not in used:rec(k+1,used|{u,w})
    rec(0,frozenset());return out
def greedy(n,cv):
    K=set()
    for i in range(n):
        if any(K|{i}<=s for s in cv):K.add(i)
    return K
v1=v2=N=0
def test(n,E):
    global v1,v2,N
    cv=cov(n,E);K=greedy(n,cv);N+=1;v1+=len(K)!=max(map(len,cv))
    for i in K:
        for j in range(n):
            if j!=i and (min(i,j),max(i,j)) not in E:
                v2+=i not in greedy(n,cov(n,E+[(min(i,j),max(i,j))]))
for n in range(2,6):
    al_=list(itertools.combinations(range(n),2))
    for m in range(2**len(al_)):test(n,[al_[k] for k in range(len(al_)) if m>>k&1])
for _ in range(1500):
    n=R.choice([6,7]);pp=R.random();test(n,[z for z in itertools.combinations(range(n),2) if R.random()<pp])
print('organs: graphs',N,'not largest',v1,'patients who lose by one more exchange that fits',v2)
# order of votes: all tournaments with up to 5 proposals
v3=v4=N=0
for n in range(2,6):
    pa=list(itertools.combinations(range(n),2))
    for m in range(2**len(pa)):
        B=[[0]*n for _ in range(n)]
        for k,(i,j) in enumerate(pa):
            if m>>k&1:B[i][j]=1
            else:B[j][i]=1
        T=next(set(s) for z in range(1,n+1) for s in itertools.combinations(range(n),z) if all(B[i][j] for i in s for j in range(n) if j not in s))
        W=set()
        for o in itertools.permutations(range(n)):
            w=o[0]
            for z in o[1:]:w=w if B[w][z] else z
            W.add(w)
        N+=1;v3+=W!=T
print('votes: tournaments',N,'winners differ from T',v3)
# science: numbers and monotonicity
f=lambda a,P,pi:a*(1-pi)/(a*(1-pi)+P*pi);print('science: false',f(.05,.8,.1),'after one repetition',1/(1+.8*.1/(.05*.9)*16))
print('science: more tries never better, violations',sum(f(1-(1-a_)**m,1-(1-P_)**m,.1)<=f(a_,P_,.1) for a_ in np.linspace(.01,.8,40) for P_ in np.linspace(a_+.01,.99,20) for m in(2,3,5,9)))
print('private answers: sd',math.sqrt(.25*.75)/.5/1000)
# cables: least number of edges for edge connectivity k, by search up to 6 places
def conn(n,E):
    s={0};ch=True
    while ch:
        ch=False
        for u,w in E:
            if (u in s)!=(w in s):s|={u,w};ch=True
    return len(s)==n
for n in range(3,7):
    for k in range(2,n):
        al_=list(itertools.combinations(range(n),2))
        for z in range(n-1,len(al_)+1):
            if any(all(conn(n,[g for g in E if g not in cut]) for cut in itertools.combinations(E,k-1)) for E in itertools.combinations(al_,z)):break
        print('cables n',n,'k',k,'least',z,'formula',-(-k*n//2),'' if z==-(-k*n//2) else 'DIFFERENT')
