import numpy as np, itertools as it, math, time, json, sys
from fractions import Fraction as Fr
from scipy.optimize import linprog
LOG=[]
def chk(ids,how):
    def d(f):
        t=time.time(); np.random.seed(7)
        r=f(); LOG.append((ids,how,r,round(time.time()-t,1))); print('ok',ids,'|',how,'|',r,'|',round(time.time()-t,1),'s',flush=True)
        return f
    return d
rng=np.random.default_rng(20261223)
def subs(n,empty=False):
    return [ [i for i in range(n) if m>>i&1] for m in range(0 if empty else 1,1<<n)]
def lp(c,A=None,b=None,Ae=None,be=None,bo=None):
    r=linprog(c,A_ub=A,b_ub=b,A_eq=Ae,b_eq=be,bounds=bo,method='highs')
    return r
def edges(n): return [(i,j) for i in range(n) for j in range(n) if i!=j]
def flowrows(n,E):
    B=np.zeros((n,len(E)))
    for e,(i,j) in enumerate(E): B[i,e]-=1;B[j,e]+=1
    return B
def cin(C,A):
    n=len(C); A=set(A); return sum(C[i][j] for i in range(n) if i not in A for j in A)
def save(name): json.dump(LOG,open(name+'.json','w'),ensure_ascii=False,indent=0,default=str)
def cour(a,b,d):   # Cournot by active-set search, linear demand
    d=np.asarray(d,float);best=None
    o=np.argsort(d)
    for k in range(len(d),0,-1):
        S=o[:k];p=(a+d[S].sum())/(k+1)
        if p>d[S].max()-1e-13: 
            q=np.zeros(len(d));q[S]=(p-d[S])/b;return p,q
    return a,np.zeros(len(d))
def br_cour(a,b,d,it_=4000):  # independent: damped best replies
    q=np.zeros(len(d))
    for _ in range(it_): q=q+.35/len(d)*2*(np.maximum(0,(a-np.asarray(d)-b*(q.sum()-q))/(2*b))-q)
    return a-b*q.sum(),q
