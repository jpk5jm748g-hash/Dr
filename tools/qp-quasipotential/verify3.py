"""Rigorous verification of  H(z, grad U(z)) <= 0  on  R = {eps <= U <= c1-eps}.

On each sub-cell the three quantities U, dU/dx, dU/dy are enclosed by the four corner
values widened by the standard bilinear-interpolation error bound
    E = ( dxi^2 * max|f_xixi| + deta^2 * max|f_etaeta| ) / 8 ,
the second/third derivative bounds coming from the B-spline control differences on the
cell (convex-hull property).  Rates are enclosed by monotonicity in x and y, and for each
channel the largest value of exp(p.nu)-1 over the momentum box is combined with the larger
(smaller) rate bound when it is positive (negative).  The result is an upper bound for the
exact maximum of H over the sub-cell.
"""
import sys, numpy as np
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import sub
NUX,NUY=sub.NUX,sub.NUY
def der_bounds(g,c):
    C=c.reshape(g.mx,g.my)
    hx,hy=g.hx,g.hy
    dx=(C[1:,:]-C[:-1,:])/hx; dy=(C[:,1:]-C[:,:-1])/hy
    uxx=(dx[1:,:]-dx[:-1,:])/hx; uyy=(dy[:,1:]-dy[:,:-1])/hy
    uxxx=(uxx[1:,:]-uxx[:-1,:])/hx; uyyy=(uyy[:,1:]-uyy[:,:-1])/hy
    uxyy=(dx[:,2:]-2*dx[:,1:-1]+dx[:,:-2])/hy**2
    uyxx=(dy[2:,:]-2*dy[1:-1,:]+dy[:-2,:])/hx**2
    def cellmax(Aarr,sx,sy):
        """max |A| over the control points that influence each cell (nx,ny)"""
        out=np.zeros((g.nx,g.ny))
        for i in range(g.nx):
            for j in range(g.ny):
                out[i,j]=np.abs(Aarr[i:i+sx,j:j+sy]).max()
        return out
    return dict(uxx=cellmax(uxx,2,4),uyy=cellmax(uyy,4,2),
                uxxx=cellmax(uxxx,1,4),uyyy=cellmax(uyyy,4,1),
                uxyy=cellmax(uxyy,3,2),uyxx=cellmax(uyxx,2,3))
J=sub.J; V0=sub.V0; DD=sub.DD; UU=sub.UU; BB=sub.BB; CC=sub.CC; RR=sub.RR
def quad_max(E,xlo,xhi,ylo,yhi):
    """exact maximum over the box of  sum_k rate_k(x,y) * E_k  (a quadratic in x,y)"""
    a0=J*E[:,0]+J*E[:,2]+V0*E[:,4]
    a1=UU*E[:,0]+DD*E[:,1]+RR*E[:,6]
    a2=BB*E[:,1]
    a3=UU*E[:,2]+DD*E[:,3]+RR*E[:,7]
    a4=BB*E[:,3]
    a5=CC*E[:,5]
    def f(x,y): return a0+a1*x+a2*x*x+a3*y+a4*y*y+a5*x*y
    best=np.maximum(np.maximum(f(xlo,ylo),f(xhi,ylo)),np.maximum(f(xlo,yhi),f(xhi,yhi)))
    with np.errstate(divide='ignore',invalid='ignore'):
        # interior critical point of y on the two vertical edges
        for x in (xlo,xhi):
            ys=np.where(a4<0,-(a3+a5*x)/(2*a4),ylo)
            ok=(a4<0)&(ys>ylo)&(ys<yhi)
            best=np.where(ok,np.maximum(best,f(x,np.where(ok,ys,ylo))),best)
        for y in (ylo,yhi):
            xs=np.where(a2<0,-(a1+a5*y)/(2*a2),xlo)
            ok=(a2<0)&(xs>xlo)&(xs<xhi)
            best=np.where(ok,np.maximum(best,f(np.where(ok,xs,xlo),y)),best)
        det=4*a2*a4-a5*a5
        xc=np.where(np.abs(det)>0,(a5*a3-2*a4*a1)/det,xlo)
        yc=np.where(np.abs(det)>0,(a5*a1-2*a2*a3)/det,ylo)
        ok=(a2<0)&(det>0)&(xc>xlo)&(xc<xhi)&(yc>ylo)&(yc<yhi)
        best=np.where(ok,np.maximum(best,f(np.where(ok,xc,xlo),np.where(ok,yc,ylo))),best)
    return best
def verify(g,c,eps,c1,m,chunk_rows=64,log=print):
    B=der_bounds(g,c)
    dxi=g.hx/m; deta=g.hy/m
    nxi=g.nx*m+1; neta=g.ny*m+1
    etaC=np.arange(neta)*deta
    worst=-1e30; nbad=0; wz=None
    prev=None
    for i0 in range(0,nxi-1,chunk_rows):
        i1=min(i0+chunk_rows+1,nxi)
        xiC=np.arange(i0,i1)*dxi
        XI,ET=np.meshgrid(xiC,etaC,indexing='ij')
        X=g.Lx*XI.ravel(); Y=g.ymap(ET.ravel())
        Gx,Gy=sub.grad_mats(g,X,Y); Ev=sub.eval_mat(g,X,Y)
        P1=(Gx@c).reshape(XI.shape); P2=(Gy@c).reshape(XI.shape); UU=(Ev@c).reshape(XI.shape)
        def mm(A):
            a=np.stack([A[:-1,:-1],A[1:,:-1],A[:-1,1:],A[1:,1:]])
            return a.min(0),a.max(0)
        p1lo,p1hi=mm(P1); p2lo,p2hi=mm(P2); ulo,uhi=mm(UU)
        ci=np.minimum(np.arange(i0,i1-1)//m,g.nx-1); cj=np.minimum(np.arange(neta-1)//m,g.ny-1)
        CI,CJ=np.meshgrid(ci,cj,indexing='ij')
        # physical derivative bounds:  dU/dx = U~_xi / Lx ,  dU/dy = U~_eta / y'(eta)
        yp=g.dy(etaC[:-1]+deta/2)[None,:]*np.ones((i1-1-i0,1))
        Ex=(dxi**2*B['uxxx'][CI,CJ]+deta**2*B['uxyy'][CI,CJ])/8/g.Lx
        Ey=(dxi**2*B['uyxx'][CI,CJ]+deta**2*B['uyyy'][CI,CJ])/8/np.maximum(yp,1e-12)
        Eu=(dxi**2*B['uxx'][CI,CJ]+deta**2*B['uyy'][CI,CJ])/8
        a1lo=p1lo-Ex; a1hi=p1hi+Ex; a2lo=p2lo-Ey; a2hi=p2hi+Ey
        Ulo=ulo-Eu; Uhi=uhi+Eu
        xlo=g.Lx*XI[:-1,:-1]; xhi=g.Lx*XI[1:,1:]
        ylo=g.ymap(ET[:-1,:-1]); yhi=g.ymap(ET[1:,1:])
        A1lo=a1lo.ravel();A1hi=a1hi.ravel();A2lo=a2lo.ravel();A2hi=a2hi.ravel()
        mA=np.empty((len(A1lo),8))
        for q in range(8):
            mA[:,q]=(A1hi if NUX[q]>0 else A1lo)*NUX[q]+(A2hi if NUY[q]>0 else A2lo)*NUY[q]
        Eh=np.exp(np.minimum(mA,60.))-1.0
        Hb=quad_max(Eh,xlo.ravel(),xhi.ravel(),ylo.ravel(),yhi.ravel())
        inR=(Uhi.ravel()>=eps)&(Ulo.ravel()<=c1-eps)
        H2=np.where(inR,Hb,-1e30)
        j=int(H2.argmax())
        if H2[j]>worst:
            worst=float(H2[j]); wz=(float(xlo.ravel()[j]),float(ylo.ravel()[j]))
        nbad+=int((H2>0).sum())
    return worst,nbad,wz
if __name__=='__main__':
    f=sys.argv[1]; nx,ny=int(sys.argv[2]),int(sys.argv[3]); eps=float(sys.argv[4]); m=int(sys.argv[5])
    g=sub.Grid(nx,ny,2.5,1.3,3.5); c=np.load(f); T=sub.cell_tables(g); Aval=sub.val_op()
    dsel=np.where((T['xhi']>=T['ylo'])&(T['xlo']<=T['yhi']))[0]
    rsel=np.where((T['k']==nx-1)|(T['l']==ny-1))[0]
    dmin=min(float((Aval@c[T['I'][q]]).min()) for q in dsel)
    rmin=min(float((Aval@c[T['I'][q]]).min()) for q in rsel)
    c1=min(dmin,rmin)
    print('diag %.6f  ring %.6f  c1 %.6f  eps %.4f  m %d'%(dmin,rmin,c1,eps,m),flush=True)
    w,nb,wz=verify(g,c,eps,c1,m)
    print('max enclosed H on R = %.3e   failing sub-cells %d   worst at %s'%(w,nb,wz))
    if w<=0: print('CERTIFIED:  W >= %.6f'%(c1-2*eps))
