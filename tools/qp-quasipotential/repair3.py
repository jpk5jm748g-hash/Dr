import sys, time, numpy as np, scipy.sparse as sp
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import sub
from scipy.sparse.linalg import lsqr
from scipy.ndimage import gaussian_filter
nx,ny=int(sys.argv[1]),int(sys.argv[2]); A=float(sys.argv[3]); SIG=float(sys.argv[4])
SUB=int(sys.argv[5]); KAP=float(sys.argv[6]); TAG=sys.argv[7]
SWEEPS=int(sys.argv[8]) if len(sys.argv)>8 else 400
WARM=sys.argv[9] if len(sys.argv)>9 else None
g=sub.Grid(nx,ny,2.5,1.3,3.5); T=sub.cell_tables(g); Aval=sub.val_op(); N=g.N
n5=501; D=np.fromfile('D500b.bin').reshape(n5,n5); Ds=gaussian_filter(D,SIG) if SIG>0 else D
def Vq(X,Y):
    i=np.clip((X/0.005+0.5).astype(int),0,n5-1); k=np.clip((Y/0.005+0.5).astype(int),0,n5-1)
    return Ds[i,k]
# sample set: global SUB grid  +  dense strip in the first few eta cells
def mk(sub_x,sub_y,j0,j1):
    a=(np.arange(nx*sub_x)+.5)/(nx*sub_x)
    b=(np.arange(j0*sub_y,j1*sub_y)+.5)/(ny*sub_y)
    P,Q=np.meshgrid(a,b,indexing='ij'); return P.ravel(),Q.ravel()
xi1,et1=mk(SUB,SUB,0,ny)
xi2,et2=mk(SUB*3,SUB*4,0,3)
xb=(np.arange(nx*SUB*4)+.5)/(nx*SUB*4); eb=np.zeros_like(xb)
yb=(np.arange(ny*SUB*4)+.5)/(ny*SUB*4); xb0=np.zeros_like(yb)
XIs=np.concatenate([xi1,xi2,xb,xb0]); ETs=np.concatenate([et1,et2,eb,yb])
XS=g.Lx*XIs; YS=g.ymap(ETs)
Gx,Gy=sub.grad_mats(g,XS,YS); L=sub.rates(XS,YS); E=sub.eval_mat(g,XS,YS); ns=len(XS)
Ez=sub.eval_mat(g,np.array([sub.ZP[0]]),np.array([sub.ZP[1]])).toarray().ravel()
dsel=np.where((T['xhi']>=T['ylo'])&(T['xlo']<=T['yhi']))[0]
rsel=np.where((T['k']==nx-1)|(T['l']==ny-1))[0]
def cellmat(cells):
    R=[];C=[];V=[]
    for q,t in enumerate(cells):
        R.append(np.repeat(np.arange(16)+16*q,16)); C.append(np.tile(T['I'][t],16)); V.append(Aval.ravel())
    return sp.coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(16*len(cells),N)).tocsr()
Dm=cellmat(dsel); Rm=cellmat(rsel)
R=[];C=[];V=[];r=0
for a in range(g.mx-2):
    for b in range(g.my): R+=[r]*3; C+=[g.idx(a,b),g.idx(a+1,b),g.idx(a+2,b)]; V+=[1.,-2.,1.]; r+=1
for a in range(g.mx):
    for b in range(g.my-2): R+=[r]*3; C+=[g.idx(a,b),g.idx(a,b+1),g.idx(a,b+2)]; V+=[1.,-2.,1.]; r+=1
Sm=sp.coo_matrix((V,(R,C)),shape=(r,N)).tocsr()
NUX,NUY=sub.NUX,sub.NUY
def phig(c):
    p1=Gx@c; p2=Gy@c
    Ee=np.exp(np.minimum(p1[:,None]*NUX+p2[:,None]*NUY,40.))
    f=(L*(Ee-1)).sum(1)+KAP*(p1*p1+p2*p2); w=L*Ee
    return f,(w*NUX).sum(1)+2*KAP*p1,(w*NUY).sum(1)+2*KAP*p2
def bound(c): return min(float((Dm@c).min()),float((Rm@c).min()))
print('samples',ns,flush=True)
if WARM: c=np.load(WARM)
else:
    tgt=A*(1-np.exp(-Vq(XS,YS)/A))
    c=lsqr(sp.vstack([E,0.03*Sm]).tocsr(),np.concatenate([tgt,np.zeros(r)]),iter_lim=900)[0]
c=c-float(Ez@c)
f,_,_=phig(c); print('start maxphi %.3e bad %d bound %.5f'%(f.max(),(f>0).sum(),bound(c)),flush=True)
Gxc=Gx.tocsr(); Gyc=Gy.tocsr(); MARG=1e-7
t0=time.time()
for sweep in range(SWEEPS):
    f,d1,d2=phig(c); bad=np.where(f>0)[0]
    if len(bad)==0: break
    for s in bad[np.argsort(-f[bad])]:
        i0,i1=Gxc.indptr[s],Gxc.indptr[s+1]; idx=Gxc.indices[i0:i1]
        gx=Gxc.data[i0:i1]; gy=Gyc.data[Gyc.indptr[s]:Gyc.indptr[s+1]]
        p1=c[idx]@gx; p2=c[idx]@gy
        Ee=np.exp(np.minimum(p1*NUX+p2*NUY,40.)); fs=(L[s]*(Ee-1)).sum()+KAP*(p1*p1+p2*p2)
        if fs<=0: continue
        w=L[s]*Ee; a1=(w*NUX).sum()+2*KAP*p1; a2=(w*NUY).sum()+2*KAP*p2
        gv=a1*gx+a2*gy; nn=float(gv@gv)
        if nn>1e-18: c[idx]-=1.2*(fs+MARG)/nn*gv
    if sweep%25==0:
        f2,_,_=phig(c); print('  sweep %d maxphi %.3e bad %d bound %.5f (%.0fs)'%(sweep,f2.max(),(f2>0).sum(),bound(c),time.time()-t0),flush=True)
c=c-float(Ez@c)
f,_,_=phig(c); print('END maxphi %.3e bad %d BOUND %.6f'%(f.max(),(f>0).sum(),bound(c)),flush=True)
np.save('r3_%s.npy'%TAG,c)
