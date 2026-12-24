"""3D magnetostatic check of the degree-one yoke (Appendix J.15, Free Energy monograph).

Finite volumes for the scalar potential, B = mu (T + M/mur - grad W).  Linear iron.
Lengths in mm, stroke along z.  Fixed magnet above the gate, moving core below it.
The core has two lugs.  Right lug: gap to the ring closes when the core rises.
Left lug: gap to a foot of the ring closes when the core falls.  An outer square frame
with two windings feeds the ring at 90 and 270 degrees through two gaps.
Version 2: the closed outer yoke of Figure 10.2 is included, and the closed gate ring is
replaced by four pole shoes, because a closed iron ring short-circuits the rotating part.
The height z0 of the shoes is scanned for the plane where the part that is uniform around
the gate circle vanishes.
Output: radial field on the gate circle for each stroke position and source.
It checks the field layout only, not any release of vacuum energy.
"""
import json, sys, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import cg
import pyamg
mu0=4e-7*np.pi; MUR=1000.; BR=1.2; MUM=1.05; G0=4.; GS=1.; coarse=len(sys.argv)>2
hx=2. if coarse else 1.; hz=1. if coarse else .5
def axis(a,b,h,far):
    e=list(np.arange(a,b+h/2,h)); d=h
    while e[-1]<far: d*=1.35; e.append(e[-1]+d)
    d=h; lo=[a]
    while lo[-1]>-far: d*=1.35; lo.append(lo[-1]-d)
    return np.array(lo[:0:-1]+e)
ex=axis(-56,56,hx,150); ez=axis(-58,24,hz,150)
cx,cz=(ex[1:]+ex[:-1])/2,(ez[1:]+ez[:-1])/2; dx,dz=np.diff(ex),np.diff(ez)
X,Y,Z=np.meshgrid(cx,cx,cz,indexing='ij'); R=np.hypot(X,Y); sh=X.shape
idx=np.arange(X.size).reshape(sh)

ANG=np.arctan2(Y,X)
def build(s,yoke=True,z0=0.):
    global Zs; Zs=Z-z0
    box=lambda x0,x1,y0,y1,z0,z1:(X>x0)&(X<x1)&(Y>y0)&(Y<y1)&(Z>z0)&(Z<z1)
    core=(R<10)&(Z>-56+s)&(Z<-5+s); m=np.ones(sh); m[core]=MUR
    m[(R>48)&(R<54)&(Z>-50)&(Z<21)]=MUR; m[(R<54)&(Z>15)&(Z<21)]=MUR; m[(R>11)&(R<54)&(Z>-50)&(Z<-44)]=MUR
    if yoke:
        zb=lambda x0,x1,y0,y1,a,b:box(x0,x1,y0,y1,a+z0,b+z0)
        top=-2-G0+z0
        shoe=abs(np.angle(np.exp(4j*ANG)))/4<np.radians(33)
        m[box(9,20,-5,5,top-4+s,top+s)&(R>9)]=MUR                     # right lug
        m[box(-20,-9,-5,5,top-4+s,top+s)&(R>9)]=MUR                   # left lug
        m[(R>16)&(R<20)&(abs(Zs)<2)&shoe]=MUR                         # gate ring
        foot=top-4-G0
        m[zb(-28,-18,-5,5,-2,2)]=MUR; m[box(-28,-24,-5,5,foot-4,z0+2)]=MUR
        m[box(-28,-12,-5,5,foot-4,foot)]=MUR                    # left arm and foot
        q=np.maximum(abs(X),abs(Y)); m[(q>32)&(q<36)&(abs(Zs)<2)]=MUR   # frame
        m[(abs(X)<3)&(abs(Y)>19)&(abs(Y)<32-GS)&(abs(Zs)<2)]=MUR       # arms 90, 270
    mag=box(-10,10,-10,10,5,15); m[mag]=MUM
    return m,mag,core

def faces(m,ax):
    d=[dx,dx,dz][ax]; sl=lambda a,b:tuple(slice(a,b) if k==ax else slice(None) for k in range(3))
    sw=[1,1,1]; sw[ax]=-1; h=(d.reshape(sw)/2/m)
    o=[k for k in range(3) if k!=ax]; dd=[dx,dx,dz]; a=[1,1,1]; b=[1,1,1]; a[o[0]]=-1; b[o[1]]=-1
    A=dd[o[0]].reshape(a)*dd[o[1]].reshape(b)
    return 1e-3*mu0*A/(h[sl(None,-1)]+h[sl(1,None)]),sl,h

def solve(s,yoke=True,which=('magnet','exciter','coil'),z0=0.):
    m,mag,core=build(s,yoke,z0); n=m.size; I=[];J=[];V=[];diag=np.zeros(n); F=[]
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
        if w=='exciter': T[(abs(X)>32)&(abs(X)<36)&(abs(Y)<14)&(abs(Z-z0)<2)]=1/28e-3; ax=1
        if w=='coil': T[core&(Z>-41+s)&(Z<-15+s)]=300/26e-3; ax=2
        i,j,g,sl,h=F[ax]; d=[dx,dx,dz][ax]; sw=[1,1,1]; sw[ax]=-1; e=T*d.reshape(sw)/2*1e-3
        f=g*(e[sl(None,-1)]+e[sl(1,None)]).ravel()               # mmf across each face
        b=np.bincount(j,f,n)-np.bincount(i,f,n)
        x,info=cg(A,b,rtol=1e-9,maxiter=600,M=P); res=float(np.linalg.norm(A@x-b)/np.linalg.norm(b))
        x=x.reshape(sh); chi=2*np.pi*np.arange(180)/180
        from scipy.interpolate import RegularGridInterpolator as RI
        g3=RI((cx,cx,cz),x); p=lambda r,z:g3(np.c_[r*np.cos(chi),r*np.sin(chi),0*chi+z0+z])
        o=dict(Br={f'{rr},{zz}':(mu0*(p(rr-1.,zz)-p(rr+1.,zz))/2e-3).tolist() for rr in(5.,9.,13.) for zz in(-1.,0.,1.)},residual=res,info=int(info))
        if w=='magnet':                                          # soft-iron energy up to a constant
            Hz=np.zeros(sh); Hz[:,:,1:-1]=-(x[:,:,2:]-x[:,:,:-2])/((cz[2:]-cz[:-2])*1e-3)
            vol=dx[:,None,None]*dx[None,:,None]*dz[None,None,:]*1e-9
            o['E']=float(-.5*BR*(Hz*vol)[mag].sum())
        out[w]=o; print(z0,s,yoke,w,info,res,round(time.time()-t0),flush=True)
    return out
t0=time.time(); print(sh,X.size)
if coarse:
    r=dict(cells=int(X.size),scan=[dict(z0=z,m=[solve(q,True,('magnet',),z) for q in(-1.,1.)],e=solve(0.,True,('exciter',),z)) for z in(-1.,1.)])
else:
    scan=[]
    for z in(-1.5,-.5,.5,1.5): scan.append(dict(z0=z,m=[solve(q,True,('magnet',),z) for q in(-.5,.5)],e=solve(0.,True,('exciter',),z)))
    u=[np.mean(k['m'][1]['magnet']['Br']['13.0,0.0'])-np.mean(k['m'][0]['magnet']['Br']['13.0,0.0']) for k in scan]; zz=[k['z0'] for k in scan]
    c=[zz[i]-u[i]*(zz[i+1]-zz[i])/(u[i+1]-u[i]) for i in range(3) if u[i]*u[i+1]<0]
    b=c[0] if c else zz[int(np.argmin(np.abs(u)))]; b=round(2*b)/2; print('uniform part',u,'plane',c,b,flush=True)
    S=[-1.5,-1.,-.5,0.,.5,1.,1.5]
    r=dict(cells=int(X.size),scan=scan,plane=b,crossings=c,s=S,yoke=[solve(q,z0=b) for q in S],bare=[solve(q,False,('magnet',)) for q in(-1.5,0.,1.5)])
json.dump(r,open(sys.argv[1],'w'))
