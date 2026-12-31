"""Longer search for steady flows that do not depend on s: starts near and between the flows already known, until the indices add to one.  usage: complete.py N phi seed minutes"""
import sys,time,numpy as np,scipy.linalg as sl
from math import *
import curved as T
N,ph,sd,TM=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])*60;Q,a,b,R=1/3600/64,.002,.0015,.12;t0=time.time();rng=np.random.default_rng(sd)
s=T.Tube(N,radians(ph),Q,a,b,R).start();c=s.steady();E=c@s.K0@c;s.E=E;lk=np.linalg.cholesky(s.K0);F=[];X=[];nrm=lambda z:sqrt(z@s.K0@z/E)
def add(o):
    if any(nrm(o-g)<=1e-4 for g in F): return
    o=s.newton(o,Q,it=8,tol=1e-10)
    if o is None: return
    q=s.B0['u'][2]@s.W;P=sl.null_space(q[None]);L=P.T@(s.K0+s.conv(s.B0,s.field(s.B0,o)))@P;M=P.T@s.M(s.B0)@P;w,V=np.linalg.eigh(M);U=V[:,w>1e-13*w[-1]]/w[w>1e-13*w[-1]]**.5;e,Y=np.linalg.eig(-U.T@L@U);k=np.argsort(-e.real)[:4]
    F.append(o);X.append([(P@(U@np.real(Y[:,j]))) for j in k if e[j].real>1e-6]+[P@(U@np.real(Y[:,k[0]]))]);i=int(np.linalg.slogdet(L)[0]);IX.append(i)
    print('FLOW %d phi %g dp %.4f distance %.4f vortices %d leading %s unstable %d real unstable %d index %d t %.0f'%(len(F),ph,s.G,nrm(o-c),T.vort(s,o)[0],np.round(e[k],3).tolist(),(e.real>1e-6).sum(),((e.real>1e-6)&(abs(e.imag)<1e-8)).sum(),i,time.time()-t0),flush=True)
IX=[];add(c);tr=0
while time.time()-t0<TM:
    tr+=1;m=rng.integers(4)
    if m==0 or len(F)==1: z=rng.standard_normal(len(c))*np.exp(-np.arange(len(c))/(10+20*rng.random()));z=np.linalg.solve(lk.T,z);d=F[rng.integers(len(F))]+z/nrm(z)*10**rng.uniform(-1,.8)
    elif m==1: j=rng.integers(len(F));v=X[j][rng.integers(len(X[j]))];d=F[j]+v/nrm(v)*rng.choice([-1,1])*10**rng.uniform(-1.3,.1)
    else:
        w=rng.dirichlet(np.ones(min(3,len(F))));J=rng.permutation(len(F))[:len(w)];d=sum(x*F[j] for x,j in zip(w*(1+(m==3)*rng.uniform(0,.6)),J));z=rng.standard_normal(len(c))*np.exp(-np.arange(len(c))/15);z=np.linalg.solve(lk.T,z);d=d+z/nrm(z)*10**rng.uniform(-2,-.5)
    o=s.newton(d,Q,it=30)
    if o is not None: add(o)
print('TOTAL phi',ph,'N',N,'flows',len(F),'sum of the indices',sum(IX),'trials',tr)
