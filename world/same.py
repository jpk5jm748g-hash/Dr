"""Attacks on Proposition 79.32: seven tests that are one, and the rows of the table of families."""
import numpy as np, itertools
from scipy.optimize import linprog
R=np.random.default_rng(7932)
def say(n,c,b):print('%-60s cases %6d  violations %d'%(n,c,b),flush=True)
def subs(n):return [[i for i in range(n) if m>>i&1] for m in range(1<<n)]
def cin(c,A):n=len(c);return sum(c[j,i] for i in A for j in range(n) if j not in A)
def test11(g,h,c,lam):   # Theorem 1.1
    n=len(g)
    for A in subs(n):
        if sum(max(lam-g[i],-h[i]) for i in A)>cin(c,A)+1e-9:return False
    return True
def flow(d,c,free=None):   # receipts t_i >= d_i by linear programming
    n=len(d);E=[(i,j) for i in range(n) for j in range(n) if i!=j];A=np.zeros((n,len(E)))
    for k,(i,j) in enumerate(E):A[i,k]+=1;A[j,k]-=1
    return linprog(np.zeros(len(E)),A_ub=A,b_ub=-np.array(d),bounds=[(0,c[i,j]) for i,j in E],method='highs').status==0
c_=dict.fromkeys(range(1,8),0);b_=dict(c_)
for _ in range(1500):
    n=int(R.integers(2,5));c=R.integers(0,4,size=(n,n)).astype(float);np.fill_diagonal(c,0);g=R.integers(-4,7,size=n).astype(float);lam=float(R.integers(-1,3))
    h=c.sum(1)+R.integers(0,3,size=n)
    t41=all(sum(g[i] for i in S)+cin(c,S)>=lam*len(S)-1e-9 for S in subs(n)[1:]);c_[1]+=1;b_[1]+=not(t41==test11(g,h,c,lam)==flow(lam-g,c))
    r=R.integers(-2,4,size=n).astype(float);t142=all(sum(r[i]-g[i] for i in S)<=cin(c,S)+1e-9 for S in subs(n));c_[2]+=1;b_[2]+=t142!=test11(g-r,h,c,0)
    big=np.full((n,n),1e4);np.fill_diagonal(big,0);b_[2]+=(g.sum()>=r.sum())!=test11(g-r,big.sum(1),big,0)
    m=R.integers(0,5,size=n).astype(float);e=np.minimum(g,m);t61=all(-sum(e[i] for i in S)<=cin(c,S)+1e-9 for S in subs(n));c_[3]+=1;b_[3]+=not(t61==test11(g,m,c,0)==flow(np.maximum(-g,-m),c))
    G=g+R.integers(-3,4,size=(3,n));lo=G.min(0);c_[4]+=1;b_[4]+=test11(lo,h,c,lam)!=flow(np.max(lam-G,axis=0),c)
    b_[4]+=all(test11(x,h,c,lam) for x in G)!=all(min(sum(x[i] for i in S) for x in G)+cin(c,S)>=lam*len(S)-1e-9 for S in subs(n)[1:])
    l=R.integers(-3,4,size=n).astype(float);c_[5]+=1;b_[5]+=all(sum(l[i] for i in S)<=cin(c,S)+1e-9 for S in subs(n))!=test11(-l,h,c,0)
    d=l;J=[i for i in range(n) if R.random()<.5] or [0];Rs=float(R.integers(0,7));t173=True   # Theorem 17.3
    for S in subs(n)[1:]:
        gap=sum(d[i] for i in S)-cin(c,S);t173&=gap<=(Rs if set(S)&set(J) else 0)+1e-9
    c2=np.zeros((n+1,n+1));c2[:n,:n]=c
    for j in J:c2[n,j]=1e4
    c_[6]+=1;b_[6]+=t173!=test11(np.r_[-d,Rs],c2.sum(1),c2,0)
for k,nm in enumerate(['4.1 without cash limits','14.1, 14.2 targets','6.1 prices and cash','4.3, 9.5, 6.16 states','16.4 debts paid in full','17.3 dates and a reserve'],1):say('79.32 '+nm,c_[k],b_[k])
# Theorem 11.11 as alliances with one more account
c=b=0
for _ in range(1500):
    n=int(R.integers(2,5));Ss=subs(n)[1:];D=R.normal(0,1,size=len(Ss));B=np.array([[i in S for i in range(n)] for S in Ss],float)
    z=linprog(np.ones(n),A_ub=-B,b_ub=-D,bounds=[(None,None)]*n,method='highs').fun;y=-linprog(-D,A_eq=B.T,b_eq=np.ones(n),method='highs').fun
    bud=z+R.normal(0,.5);A=np.c_[-B,np.zeros(len(Ss))];A=np.vstack([A,np.r_[np.zeros(n),-1]])
    ok=linprog(np.zeros(n+1),A_ub=A,b_ub=np.r_[-D,bud],A_eq=[np.ones(n+1)],b_eq=[0],bounds=[(None,None)]*(n+1),method='highs').status==0
    c+=1;b+=abs(z-y)>1e-6 or ok!=(bud>=y)
say('79.32 table: 11.11 with the budget as an account',c,b)
# 2.8 = 3.24 with effectiveness one and no caps; 8.5 = 3.24 from zero
c=b=0
for _ in range(20000):
    w,a=R.uniform(.2,3,3),R.uniform(.2,3,3);Bu=R.uniform(.1,9);z=R.uniform(0,5,3)
    lo,hi=0,1e3
    def cost(y,z,a):return sum(w[i]/a[i]*max(0,y-z[i]) for i in range(3))
    def best(z,a):
        l,u=0.,1e3
        for _ in range(60):
            m=(l+u)/2
            if cost(m,z,a)<=Bu:l=m
            else:u=m
        return l
    c+=1;b+=abs(best(np.zeros(3),a)-Bu/sum(w/a))>1e-6
say('79.32 table: 8.5 as 3.24 from zero',c,b)
