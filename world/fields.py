"""Random tests of the eleven further theorems."""
import numpy as np
from math import comb
from itertools import permutations
r=np.random.default_rng(11);S=lambda n,b:print('%-22s violations %d'%(n,b),flush=True)
b=0
for _ in range(5000):
    n=int(r.integers(1,60));s=r.uniform(.05,.9);m=int(r.integers(1,6));g,L=r.uniform(.1,1),r.uniform(1,50);T=lambda n:sum(comb(n,k)*s**k*(1-s)**(n-k) for k in range(m,n+1))
    b+=((1-T(n))*g-T(n)*L<=0)!=(T(n)>=g/(g+L)) and abs(T(n)-g/(g+L))>1e-9;b+=T(n+1)<T(n)-1e-12
S('nuclear',b);b=0
for _ in range(20000):
    g,v,q,e=r.uniform(.01,1,4);f=np.linspace(0,60,6001);ok=((q*f>=g)&(v>=e*f)).any();c=g*e<=v*q;b+=ok and not c;b+=c and g/q<60 and v/e-g/q>.02 and not ok
S('deposits on claims',b);b=0
for _ in range(3000):
    n=int(r.integers(2,8));W,kl=r.uniform(.5,5),r.uniform(.2,3);s=W*(n-1)/(n*n*kl);x=np.linspace(1e-6,8*s,20001);u=lambda x,o:W*x/(x+o)-kl*(x+o);b+=u(x,(n-1)*s).max()>u(s,(n-1)*s)+1e-9;b+=W/n-kl*n*s*.5<W/n-kl*n*s
S('race to AI',b);b=0
for _ in range(20000):
    d,B,h=r.uniform(.1,.99),*r.uniform(0,1,2);e=np.linspace(0,1,2001);ok=((e>=h)&((B-e)/(1-d)>=B)).any();b+=ok!=(h<=d*B) and abs(h-d*B)>1e-3
S('leaving dictatorship',b);b=0
for _ in range(5000): # refugees: convex costs a x^2/2
    n=int(r.integers(2,7));a=r.uniform(.2,3,n);q=r.uniform(0,1,n);Q=q.sum();p=Q/(1/a).sum();x=p/a;b+=((a*x*x/2+p*(q-x))>a*q*q/2+1e-9).any();z=r.dirichlet(np.ones(n))*Q;b+=(a*z*z/2).sum()<(a*x*x/2).sum()-1e-9
S('refugee places',b);b=0
def V(w,A,i,j): # best use of water of countries i..j, benefits A log(1+x), water flows down
    x=np.zeros(j-i);
    lo=[(k,) for k in range(i,j)];blocks=[]
    for k in range(i,j):
        blocks.append([k,k+1])
        def lam(B): # price of water in block
            a=A[B[0]:B[1]];W=w[B[0]:B[1]].sum();l,h=1e-9,a.max()
            for _ in range(60):
                m=(l+h)/2
                if np.maximum(a/m-1,0).sum()>W:l=m
                else:h=m
            return h
        while len(blocks)>1 and lam(blocks[-1])>lam(blocks[-2])+1e-12:q=blocks.pop();blocks[-1][1]=q[1]
    return sum((lambda a,m:(a*np.log1p(np.maximum(a/m-1,0))).sum())(A[B[0]:B[1]],lam(B)) for B in blocks)
for _ in range(400):
    n=4;w=r.uniform(.05,2,n);A=r.uniform(.2,2,n);c=[0]+[V(w,A,0,k) for k in range(1,n+1)];pay=np.diff(c)
    for i in range(n):
        for j in range(i+1,n+1):b+=pay[i:j].sum()<V(w,A,i,j)-1e-6
S('river',b);b=0
for _ in range(3000):
    n=int(r.integers(2,30));v,k=r.uniform(.5,3,2);t=v*(n-1)/(2*n);q=v/(2*k*n);x=np.linspace(0,v/k,20001);b+=(x*(v-t-k*((n-1)*q+x))).max()>q*(v-t-k*n*q)+1e-9;b+=v*v/(4*k)<n*v*v/(k*(n+1)**2)-1e-12
S('orbit and seabed',b);b=0
for _ in range(20000):
    s,a,L=20+r.uniform(0,5),r.uniform(58,68),r.uniform(75,90);dL=1e-4;b+=abs((a+dL*(a-s)/(L-s)-s)/(L+dL-a-dL*(a-s)/(L-s))-(a-s)/(L-a))>1e-8
    lam,Lo,G=r.uniform(1,3),*r.uniform(0,1,2);y=np.linspace(0,1,1001)*G;b+=(y-lam*Lo>=0).any()!=(G>=lam*Lo) and abs(G-lam*Lo)>1e-9
    p,s1,B,c=r.uniform(.05,1),r.uniform(0,1),r.uniform(0,5),r.uniform(0,1);b+=(p*B>c)!=(c/(p*B)<1)
S('ageing, losses, school',b)
