import sys, numpy as np
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import sub
from verify3 import der_bounds, quad_max
NUX,NUY=sub.NUX,sub.NUY
def enclose(g,c,B,xi0,xi1,et0,et1,eps,c1):
    """upper bound of H on each box [xi0,xi1]x[et0,et1]; returns (Hbound, inR)"""
    n=len(xi0)
    XI=np.concatenate([xi0,xi1,xi0,xi1]); ET=np.concatenate([et0,et0,et1,et1])
    X=g.Lx*XI; Y=g.ymap(ET)
    Gx,Gy=sub.grad_mats(g,X,Y); Ev=sub.eval_mat(g,X,Y)
    P1=(Gx@c).reshape(4,n); P2=(Gy@c).reshape(4,n); U=(Ev@c).reshape(4,n)
    ci=np.clip((0.5*(xi0+xi1)/g.hx).astype(int),0,g.nx-1)
    cj=np.clip((0.5*(et0+et1)/g.hy).astype(int),0,g.ny-1)
    dxi=xi1-xi0; det=et1-et0
    ypm=g.dy(0.5*(et0+et1))
    Ex=(dxi**2*B['uxxx'][ci,cj]+det**2*B['uxyy'][ci,cj])/8/g.Lx
    Ey=(dxi**2*B['uyxx'][ci,cj]+det**2*B['uyyy'][ci,cj])/8/np.maximum(g.dy(et0),1e-12)
    Eu=(dxi**2*B['uxx'][ci,cj]+det**2*B['uyy'][ci,cj])/8
    a1lo=P1.min(0)-Ex; a1hi=P1.max(0)+Ex
    a2lo=P2.min(0)-Ey; a2hi=P2.max(0)+Ey
    Ulo=U.min(0)-Eu; Uhi=U.max(0)+Eu
    xlo=g.Lx*xi0; xhi=g.Lx*xi1; ylo=g.ymap(et0); yhi=g.ymap(et1)
    mA=np.empty((n,8))
    for q in range(8):
        mA[:,q]=(a1hi if NUX[q]>0 else a1lo)*NUX[q]+(a2hi if NUY[q]>0 else a2lo)*NUY[q]
    Eh=np.exp(np.minimum(mA,60.))-1.0
    Hb=quad_max(Eh,xlo,xhi,ylo,yhi)
    inR=(Uhi>=eps)&(Ulo<=c1-eps)
    return np.where(inR,Hb,-1e30)
def run(g,c,eps,c1,m,levels=5,chunk=300000,log=print,shard=0,nshards=1):
    B=der_bounds(g,c)
    dxi=g.hx/m; det=g.hy/m
    rows=np.arange(g.nx*m); rows=rows[rows%nshards==shard]
    xi=rows*dxi; et=np.arange(g.ny*m)*det
    XI,ET=np.meshgrid(xi,et,indexing='ij'); XI=XI.ravel(); ET=ET.ravel()
    dx=np.full(len(XI),dxi); dy=np.full(len(XI),det)
    for lev in range(levels):
        bx=[];be=[];bdx=[];bdy=[]; nb=0; worst=-1e30
        for s in range(0,len(XI),chunk):
            x0=XI[s:s+chunk]; e0=ET[s:s+chunk]; d1=dx[s:s+chunk]; d2=dy[s:s+chunk]
            H=enclose(g,c,B,x0,x0+d1,e0,e0+d2,eps,c1)
            worst=max(worst,float(H.max()))
            k=np.where(H>0)[0]
            if len(k): bx.append(x0[k]);be.append(e0[k]);bdx.append(d1[k]);bdy.append(d2[k]); nb+=len(k)
        log('  level %d: boxes %9d  failing %8d  worst %.3e'%(lev,len(XI),nb,worst))
        if nb==0: return True,worst,lev
        XI=np.concatenate(bx); ET=np.concatenate(be); dx=np.concatenate(bdx); dy=np.concatenate(bdy)
        f=np.array([0.,.25,.5,.75])
        XI=np.repeat(XI,16)+np.tile(np.repeat(f,4),len(XI))*np.repeat(dx,16)
        ETn=np.repeat(ET,16)+np.tile(np.tile(f,4),len(ET))*np.repeat(dy,16)
        dx=np.repeat(dx,16)/4; dy=np.repeat(dy,16)/4; ET=ETn
        if len(XI)>60_000_000: log('  too many boxes'); return False,worst,lev
    return False,worst,levels
if __name__=='__main__':
    f=sys.argv[1]; nx,ny=int(sys.argv[2]),int(sys.argv[3]); eps=float(sys.argv[4]); m=int(sys.argv[5])
    lev=int(sys.argv[6]) if len(sys.argv)>6 else 5
    shard=int(sys.argv[7]) if len(sys.argv)>7 else 0
    nsh=int(sys.argv[8]) if len(sys.argv)>8 else 1
    g=sub.Grid(nx,ny,2.5,1.3,3.5); c=np.load(f); T=sub.cell_tables(g); Aval=sub.val_op()
    dsel=np.where((T['xhi']>=T['ylo'])&(T['xlo']<=T['yhi']))[0]
    rsel=np.where((T['k']==nx-1)|(T['l']==ny-1))[0]
    dmin=min(float((Aval@c[T['I'][q]]).min()) for q in dsel)
    rmin=min(float((Aval@c[T['I'][q]]).min()) for q in rsel)
    c1=min(dmin,rmin)
    print('diag %.6f ring %.6f c1 %.6f eps %.4f m %d'%(dmin,rmin,c1,eps,m),flush=True)
    print('shard %d of %d'%(shard,nsh),flush=True)
    ok,w,l=run(g,c,eps,c1,m,levels=lev,shard=shard,nshards=nsh)
    print(('SHARD OK  (certifies W >= %.6f once all shards pass)'%(c1-2*eps)) if ok else 'SHARD FAILED (levels used %d, worst %.3e)'%(l,w))
    sys.exit(0 if ok else 1)
