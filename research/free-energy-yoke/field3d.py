"""3D magnetostatic check of the degree-one yoke (Appendix J.15, Free Energy monograph).

Finite volumes for the scalar potential, B = mu (T + M/mur - grad W).  Linear iron.
Lengths in mm, stroke along z.  Fixed magnet above the gate, moving core below it.
The core has two lugs.  Right lug: gap to the ring closes when the core rises.
Left lug: gap to a foot of the ring closes when the core falls.  An outer square frame
with two windings feeds the ring at 90 and 270 degrees through two gaps.
Output: radial field on the gate circle for each stroke position and source.
It checks the field layout only, not any release of vacuum energy.
"""
import json, sys, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import cg
import pyamg
mu0=4e-7*np.pi; MUR=1000.; BR=1.2; MUM=1.05; G0=7.; GS=1.; coarse=len(sys.argv)>2
hx=2. if coarse else 1.; hz=1. if coarse else .5
def axis(a,b,h,far):
    e=list(np.arange(a,b+h/2,h)); d=h
    while e[-1]<far: d*=1.35; e.append(e[-1]+d)
    d=h; lo=[a]
    while lo[-1]>-far: d*=1.35; lo.append(lo[-1]-d)
    return np.array(lo[:0:-1]+e)
ex=axis(-40,40,hx,120); ez=axis(-50,18,hz,120)
cx,cz=(ex[1:]+ex[:-1])/2,(ez[1:]+ez[:-1])/2; dx,dz=np.diff(ex),np.diff(ez)
X,Y,Z=np.meshgrid(cx,cx,cz,indexing='ij'); R=np.hypot(X,Y); sh=X.shape
idx=np.arange(X.size).reshape(sh)

def build(s,yoke=True):
    box=lambda x0,x1,y0,y1,z0,z1:(X>x0)&(X<x1)&(Y>y0)&(Y<y1)&(Z>z0)&(Z<z1)
    core=(R<10)&(Z>-43+s)&(Z<-5+s); m=np.ones(sh); m[core]=MUR
    if yoke:
        top=-2-G0
        m[box(9,20,-3,3,top-4+s,top+s)]=MUR                     # right lug
        m[box(-20,-9,-3,3,top-4+s,top+s)]=MUR                   # left lug
        m[(R>16)&(R<20)&(abs(Z)<2)]=MUR                         # gate ring
        foot=top-4-G0
        m[box(-28,-18,-3,3,-2,2)]=MUR; m[box(-28,-24,-3,3,foot-4,2)]=MUR
        m[box(-28,-15,-3,3,foot-4,foot)]=MUR                    # left arm and foot
        q=np.maximum(abs(X),abs(Y)); m[(q>32)&(q<36)&(abs(Z)<2)]=MUR   # frame
        m[(abs(X)<3)&(abs(Y)>19)&(abs(Y)<32-GS)&(abs(Z)<2)]=MUR       # arms 90, 270
    mag=box(-10,10,-10,10,5,15); m[mag]=MUM
    return m,mag,core

def faces(m,ax):
    d=[dx,dx,dz][ax]; sl=lambda a,b:tuple(slice(a,b) if k==ax else slice(None) for k in range(3))
    sw=[1,1,1]; sw[ax]=-1; h=(d.reshape(sw)/2/m)
    o=[k for k in range(3) if k!=ax]; dd=[dx,dx,dz]; a=[1,1,1]; b=[1,1,1]; a[o[0]]=-1; b[o[1]]=-1
    A=dd[o[0]].reshape(a)*dd[o[1]].reshape(b)
    return 1e-3*mu0*A/(h[sl(None,-1)]+h[sl(1,None)]),sl,h

def solve(s,yoke=True,which=('magnet','exciter','coil')):
    m,mag,core=build(s,yoke); n=m.size; I=[];J=[];V=[];diag=np.zeros(n); F=[]
    for ax in range(3):
        G,sl,h=faces(m,ax); i=idx[sl(None,-1)].ravel(); j=idx[sl(1,None)].ravel(); g=np.broadcast_to(G,idx[sl(None,-1)].shape).ravel()
        I+=[i,j]; J+=[j,i]; V+=[-g,-g]; diag+=np.bincount(i,g,n)+np.bincount(j,g,n); F.append((i,j,g,sl,h))
    edge=np.zeros(sh,bool)
    for ax in range(3):
        for k in(0,-1): t=[slice(None)]*3; t[ax]=k; edge[tuple(t)]=True
    diag[edge.ravel()]+=diag.mean()                              # potential zero far away
    A=sp.csr_matrix((np.concatenate(V+[diag]),(np.concatenate(I+[np.arange(n)]),np.concatenate(J+[np.arange(n)]))),(n,n))
    ml=pyamg.smoothed_aggregation_solver(A,max_coarse=500); P=ml.aspreconditioner(); out={}
    for w in which:
        T=np.zeros(sh)                                           # A/m, one direction per source
        if w=='magnet': T[mag]=BR/mu0/MUM; ax=2
        if w=='exciter': T[(abs(X)>32)&(abs(X)<36)&(abs(Y)<14)&(abs(Z)<2)]=1/28e-3; ax=1
        if w=='coil': T[core&(Z>-41+s)&(Z<-15+s)]=300/26e-3; ax=2
        i,j,g,sl,h=F[ax]; d=[dx,dx,dz][ax]; sw=[1,1,1]; sw[ax]=-1; e=T*d.reshape(sw)/2*1e-3
        f=g*(e[sl(None,-1)]+e[sl(1,None)]).ravel()               # mmf across each face
        b=np.bincount(j,f,n)-np.bincount(i,f,n)
        x,info=cg(A,b,rtol=1e-9,maxiter=600,M=P); res=float(np.linalg.norm(A@x-b)/np.linalg.norm(b))
        x=x.reshape(sh); chi=2*np.pi*np.arange(180)/180
        from scipy.interpolate import RegularGridInterpolator as RI
        g3=RI((cx,cx,cz),x); p=lambda r:g3(np.c_[r*np.cos(chi),r*np.sin(chi),0*chi])
        o=dict(Br=(mu0*(p(12.)-p(14.))/2e-3).tolist(),U=p(14.).tolist(),residual=res,info=int(info))
        if w=='magnet':                                          # soft-iron energy up to a constant
            Hz=np.zeros(sh); Hz[:,:,1:-1]=-(x[:,:,2:]-x[:,:,:-2])/((cz[2:]-cz[:-2])*1e-3)
            vol=dx[:,None,None]*dx[None,:,None]*dz[None,None,:]*1e-9
            o['E']=float(-.5*BR*(Hz*vol)[mag].sum())
        out[w]=o; print(s,yoke,w,info,res,round(time.time()-t0),flush=True)
    return out
t0=time.time(); print(sh,X.size)
S=[-1.,0.,1.] if coarse else [-1.5,-1.,-.5,0.,.5,1.,1.5]
r=dict(cells=int(X.size),s=S,yoke=[solve(s) for s in S],bare=[solve(s,False,('magnet',)) for s in(S[0],0.,S[-1])],bare_s=[S[0],0.,S[-1]])
json.dump(r,open(sys.argv[1],'w'))
