import sys, time, numpy as np, scipy.sparse as sp
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import sub
nx,ny=int(sys.argv[1]),int(sys.argv[2]); SUB=int(sys.argv[3]); M0=float(sys.argv[4])
EPS=float(sys.argv[5]); TAG=sys.argv[6]; SWEEPS=int(sys.argv[7]); WARM=sys.argv[8]
g=sub.Grid(nx,ny,2.5,1.3,3.5); T=sub.cell_tables(g); Aval=sub.val_op(); N=g.N
def mk(sx,sy,j0,j1):
    a=(np.arange(nx*sx)+.5)/(nx*sx); b=(np.arange(j0*sy,j1*sy)+.5)/(ny*sy)
    P,Q=np.meshgrid(a,b,indexing='ij'); return P.ravel(),Q.ravel()
x1,e1=mk(SUB,SUB,0,ny); x2,e2=mk(SUB*3,SUB*4,0,3)
xb=(np.arange(nx*SUB*4)+.5)/(nx*SUB*4); yb=(np.arange(ny*SUB*4)+.5)/(ny*SUB*4)
XIs=np.concatenate([x1,x2,xb,np.zeros_like(yb)]); ETs=np.concatenate([e1,e2,np.zeros_like(xb),yb])
XS=g.Lx*XIs; YS=g.ymap(ETs)
Gx,Gy=sub.grad_mats(g,XS,YS); L=sub.rates(XS,YS); Ev=sub.eval_mat(g,XS,YS); ns=len(XS)
Ez=sub.eval_mat(g,np.array([sub.ZP[0]]),np.array([sub.ZP[1]])).toarray().ravel()
dsel=np.where((T['xhi']>=T['ylo'])&(T['xlo']<=T['yhi']))[0]
rsel=np.where((T['k']==nx-1)|(T['l']==ny-1))[0]
def cellmat(cells):
    R=[];C=[];V=[]
    for q,t in enumerate(cells):
        R.append(np.repeat(np.arange(16)+16*q,16)); C.append(np.tile(T['I'][t],16)); V.append(Aval.ravel())
    return sp.coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(16*len(cells),N)).tocsr()
Dm=cellmat(dsel); Rm=cellmat(rsel)
NUX,NUY=sub.NUX,sub.NUY
def c1of(c): return min(float((Dm@c).min()),float((Rm@c).min()))
def state(c):
    p1=Gx@c; p2=Gy@c; U=Ev@c
    Ee=np.exp(np.minimum(p1[:,None]*NUX+p2[:,None]*NUY,40.))
    H=(L*(Ee-1)).sum(1); w=L*Ee
    return H,U,(w*NUX).sum(1),(w*NUY).sum(1),p1,p2
c=np.load(WARM); c=c-float(Ez@c)
Gxc=Gx.tocsr(); Gyc=Gy.tocsr()
print('samples',ns,flush=True); t0=time.time()
for sweep in range(SWEEPS):
    H,U,d1,d2,p1,p2=state(c); c1=c1of(c)
    band=(U>=EPS*0.8)&(U<=c1-EPS*0.8)
    f=np.where(band,H+M0,-1.0)
    bad=np.where(f>0)[0]
    if len(bad)==0: break
    for s in bad[np.argsort(-f[bad])]:
        i0,i1=Gxc.indptr[s],Gxc.indptr[s+1]; idx=Gxc.indices[i0:i1]
        gx=Gxc.data[i0:i1]; gy=Gyc.data[Gyc.indptr[s]:Gyc.indptr[s+1]]
        q1=c[idx]@gx; q2=c[idx]@gy
        Ee=np.exp(np.minimum(q1*NUX+q2*NUY,40.)); fs=(L[s]*(Ee-1)).sum()+M0
        if fs<=0: continue
        w=L[s]*Ee; a1=(w*NUX).sum(); a2=(w*NUY).sum()
        gv=a1*gx+a2*gy; nn=float(gv@gv)
        if nn>1e-18: c[idx]-=1.2*fs/nn*gv
    if sweep%25==0:
        H,U,_,_,_,_=state(c); c1=c1of(c); band=(U>=EPS*0.8)&(U<=c1-EPS*0.8)
        print('  sweep %d  worstH(band) %.3e  bad %d  c1 %.5f  (%.0fs)'
              %(sweep,np.where(band,H,-9).max(),int((np.where(band,H+M0,-1)>0).sum()),c1,time.time()-t0),flush=True)
c=c-float(Ez@c)
H,U,_,_,_,_=state(c); c1=c1of(c); band=(U>=EPS*0.8)&(U<=c1-EPS*0.8)
print('END worstH(band) %.3e  bad %d  c1 %.6f  ->  bound %.6f'
      %(np.where(band,H,-9).max(),int((np.where(band,H+M0,-1)>0).sum()),c1,c1-2*EPS),flush=True)
np.save('r4_%s.npy'%TAG,c)
