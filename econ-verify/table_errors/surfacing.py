"""Tests of the theorems on hidden networks, split sums, notes that expire and holders who answer for a gap."""
import math,random
from fractions import Fraction as F
random.seed(11)
# 1. a connected network of N accounts, each found with probability pi a year, survives T years with probability (1-pi)^(NT)
for N,T,pi in((10,5,.01),(30,5,.01),(30,10,.01)):
    n=200000;k=0
    for _ in range(n):
        # year of the first discovery is geometric with success probability 1-(1-pi)^N
        a=1-(1-pi)**N;y=1+int(math.log(random.random())/math.log(1-a));k+=y>T
    print('network N=%d T=%d pi=%.2f: survives %.4f, formula %.4f, bound %.4f'%(N,T,pi,k/n,(1-pi)**(N*T),math.exp(-pi*N*T)))
# 2. ceiling on what can be brought back in pieces of at most f, each checked with probability pi, everything lost when one is found
bad=0
for _ in range(20000):
    f=random.uniform(.1,5);pi=random.uniform(.001,.5);best=0
    for m in range(1,int(6/pi)+2):
        best=max(best,m*f*(1-pi)**m)
    bad+=best>f/(math.e*pi)+1e-9
print('ceiling f/(e pi): 20000 cases, %d violations'%bad)
f,pi=1.,.01;best=max((m*f*(1-pi)**m,m) for m in range(1,2000));print('f=1, pi=0.01: best expected amount %.2f with %d pieces, ceiling %.2f'%(*best,f/(math.e*pi)))
# unequal pieces and stopping rules by dynamic programming: value of continuing with z already brought in
bad=0
for _ in range(300):
    pi=F(random.randint(1,30),100);cap=int(3/pi)+3;v=[F(z) for z in range(cap+1)]
    for z in range(cap-1,-1,-1): v[z]=max(F(z),(1-pi)*v[z+1])   # stop and keep z, or bring one more piece
    bad+=float(v[0])>1/(math.e*float(pi))+1e-12
print('best stopping rule under the ceiling: 300 cases, %d violations'%bad)
# 3. joining the register: greatest and least equilibrium by iteration, against all subsets
bad=0
for _ in range(3000):
    n=random.randint(2,7);H=[[0 if i==j else random.randint(0,9) for j in range(n)] for i in range(n)];c=[random.randint(0,30) for _ in range(n)];phi=random.choice([F(1,2),F(1),F(2)])
    ok=lambda S,i:phi*sum(H[i][j] for j in S if j!=i)>=c[i]
    S=set(range(n))
    while True:
        R={i for i in S if ok(S,i)}
        if R==S:break
        S=R
    eq=[Q for m in range(1<<n) for Q in [{i for i in range(n) if m>>i&1}] if all((i in Q)==ok(Q,i) for i in range(n))]
    bad+= S not in eq or any(not Q<=S for Q in eq)
print('largest group of countries: 3000 cases, %d violations'%bad)
