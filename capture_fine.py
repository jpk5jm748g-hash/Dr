#!/usr/bin/env python3
"""Section 8.2.18 (pp. 7348-7349): finite two-state bath, unequal losses, free stopping, T=1.
Model of x/8.2/verify_r7.py and certify_r7.py unchanged.  Floating optimisation of piecewise-constant
controls (g in [-1,1], detuning in [-1/2,1/2]) only proposes a schedule; the reported lower bound is an
exact rational Taylor certificate of the cavity population for that schedule, as in certify_r7.py.
usage: capture_fine.py NBINS SEED"""
import sys,json,time,itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from fractions import Fraction as F
from math import factorial
nb=int(sys.argv[1]); seed=int(sys.argv[2]); t0=time.time()
I2=np.eye(2);X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1.]);Pe=np.diag([1.,0.]);Pc=np.diag([0.,1.]);Hb=np.diag([0.,.3])
rho0=np.kron(Pe,np.diag([.8,.2])).astype(complex);de,dc,phi,bath=.08,.12,.10,.15
loss=np.kron(de*Pe+dc*Pc,I2);zd=np.kron(Z,I2);meas=np.kron(Pc,I2)
def gen(g,d):
    H=np.kron(g*X+d*Z/2,I2)+np.kron(I2,Hb)+bath*np.kron(Pe,X)
    return -1j*(np.kron(np.eye(4),H)-np.kron(H.T,np.eye(4)))-.5*(np.kron(np.eye(4),loss)+np.kron(loss.T,np.eye(4)))+phi/2*(np.kron(zd.T,zd)-np.eye(16))
def pops(u):
    v=rho0.reshape(-1,order='F');out=[]
    for k in range(nb):
        v=expm(gen(u[2*k],u[2*k+1])/nb)@v;r=v.reshape((4,4),order='F');out.append(float(np.trace(meas@r).real))
    return out
rng=np.random.default_rng(seed);best=None
starts=[np.tile([-1.,0.],nb)]+[np.c_[rng.uniform(-1,1,nb),rng.uniform(-.5,.5,nb)].ravel() for _ in range(5)]
for s in starts:
    r=minimize(lambda u:-pops(u)[-1],s,method='L-BFGS-B',bounds=[(-1,1),(-.5,.5)]*nb,options={'maxiter':400})
    v=max(pops(r.x))
    if best is None or v>best[0]:best=(v,r.x)
u=[F(round(x*1000),1000) for x in best[1]]
u=[max(F(-1),min(F(1),a)) if i%2==0 else max(F(-1,2),min(F(1,2),a)) for i,a in enumerate(u)]
# exact certificate (basis e0,e1,c0,c1 as in certify_r7.py)
n=4;d=[F(2,25),F(2,25),F(3,25),F(3,25)];zz=[1,1,-1,-1];ph=F(1,10)
Rm=[[F(0)]*n for _ in range(n)];Jm=[[F(0)]*n for _ in range(n)];Rm[0][0]=F(4,5);Rm[1][1]=F(1,5)
h=F(1,nb);N=14;eps=F(1,10**40);err=F(0);vals=[]
def rnd(x):return F(round(x/eps))*eps
for k in range(nb):
    g,dl=u[2*k],u[2*k+1]
    H=[[F(0)]*n for _ in range(n)]
    for i in (1,3):H[i][i]=F(3,10)
    H[0][1]=H[1][0]=F(3,20);H[0][2]=H[2][0]=H[1][3]=H[3][1]=g
    for i in range(n):H[i][i]+=dl*zz[i]/2
    def comm(A,i,j):return sum(H[i][q]*A[q][j]-A[i][q]*H[q][j] for q in range(n))
    def act(R,J):
        Xr=[[F(0)]*n for _ in range(n)];Yr=[[F(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                w=-(d[i]+d[j])/2+ph*(zz[i]*zz[j]-1)/2
                Xr[i][j]=comm(J,i,j)+w*R[i][j];Yr[i][j]=-comm(R,i,j)+w*J[i][j]
        return Xr,Yr
    R,J=[r[:] for r in Rm],[r[:] for r in Jm];PR=[r[:] for r in Rm];PJ=[r[:] for r in Jm]
    for m in range(1,N+1):
        R,J=act(R,J)
        for i in range(n):
            for j in range(n):
                R[i][j]*=h/m;J[i][j]*=h/m;PR[i][j]+=R[i][j];PJ[i][j]+=J[i][j]
    Lk=2*(abs(g)+abs(dl)/2+F(3,10)+F(3,20))+F(3,25)+ph
    err+=(Lk*h)**(N+1)/factorial(N+1)+16*eps
    Rm=[[rnd(x) for x in r] for r in PR];Jm=[[rnd(x) for x in r] for r in PJ]
    vals.append(Rm[2][2]+Rm[3][3]-err)
k=max(range(nb),key=lambda i:vals[i])
print('CAPTURE',json.dumps(dict(bins=nb,seed=seed,float_best=best[0],certified_lower=float(vals[k]),certified_lower_exact_num=str(vals[k].numerator)[:60],stop_bin=k+1,stop_time=str(F(k+1,nb)),error_bound=float(err),controls=[str(x) for x in u],seconds=round(time.time()-t0))),flush=True)
