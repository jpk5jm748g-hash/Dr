"""Certified lower bound for the chapter-1 jump quasipotential via a spline subsolution.

W = inf { I(phi) : phi(0)=z+, phi(T) in {x=y} }.  If U is C^1 with
H(z, grad U(z)) <= 0 for every z in the closed positive quadrant, then for any path
I(phi) >= U(phi(T)) - U(z+).  Hence W >= min_{x=y} U - U(z+).

U is a tensor-product uniform cubic B-spline in coordinates (xi,eta), with
x = Lx*xi and y = Ly*(exp(kap*eta)-1)/(exp(kap)-1), constant in a collar at the
box boundary and extended by that constant outside the box (grad U = 0, H = 0 there).
All cell bounds use the Bernstein/convex-hull property, so they are rigorous.
"""
import numpy as np, scipy.sparse as sp

J=V0=1/2000.; DD=0.1; UU=551/500.; BB=1.0; CC=9.0; RR=1/1000.
NUX=np.array([1,-1,0,0,1,-1,-1,1],float); NUY=np.array([0,0,1,-1,1,-1,1,-1],float)
ZP=np.array([0.9997499374843711, 0.00025006253127])

def rates(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    return np.stack([J+UU*x, DD*x+BB*x*x, J+UU*y, DD*y+BB*y*y,
                     np.full_like(x,V0), CC*x*y, RR*x, RR*y],-1)
def H(x,y,p1,p2):
    l=rates(x,y); return (l*(np.exp(p1[...,None]*NUX+p2[...,None]*NUY)-1)).sum(-1)

M3=np.array([[1,4,1,0],[0,4,2,0],[0,2,4,0],[0,1,4,1]],float)/6.
M2=np.array([[1,1,0],[0,2,0],[0,1,1]],float)/2.

class Grid:
    def __init__(s,nx,ny,Lx,Ly,kap):
        s.nx,s.ny,s.Lx,s.Ly,s.kap=nx,ny,Lx,Ly,kap
        s.hx=1.0/nx; s.hy=1.0/ny
        s.mx=nx+3; s.my=ny+3            # coefficients per axis
        s.N=s.mx*s.my
        s.xi=np.arange(nx+1)*s.hx; s.eta=np.arange(ny+1)*s.hy
        s.xn=Lx*s.xi
        s.yn=Ly*(np.exp(kap*s.eta)-1)/(np.exp(kap)-1)
    def ymap(s,eta): return s.Ly*(np.exp(s.kap*eta)-1)/(np.exp(s.kap)-1)
    def dy(s,eta):   return s.Ly*s.kap*np.exp(s.kap*eta)/(np.exp(s.kap)-1)
    def xi_of(s,x):  return x/s.Lx
    def eta_of(s,y): return np.log(1+y*(np.exp(s.kap)-1)/s.Ly)/s.kap
    def idx(s,i,j):  return i*s.my+j

def bspl_vals(u):
    """cubic uniform B-spline basis values at local parameter u in [0,1) -> 4 weights"""
    u=np.asarray(u,float); u2=u*u; u3=u2*u
    return np.stack([(1-u)**3, 4-6*u2+3*u3, 1+3*u+3*u2-3*u3, u3],-1)/6.

def eval_mat(g,X,Y):
    """sparse matrix E with U(X,Y) = E @ c"""
    xi=g.xi_of(np.asarray(X,float)); eta=g.eta_of(np.asarray(Y,float))
    kx=np.clip((xi/g.hx).astype(int),0,g.nx-1); ky=np.clip((eta/g.hy).astype(int),0,g.ny-1)
    ux=xi/g.hx-kx; uy=eta/g.hy-ky
    Bx=bspl_vals(ux); By=bspl_vals(uy)
    n=len(xi); rows=[];cols=[];vals=[]
    for a in range(4):
        for b in range(4):
            rows.append(np.arange(n)); cols.append(g.idx(kx+a,ky+b)); vals.append(Bx[:,a]*By[:,b])
    return sp.coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),
                         shape=(n,g.N)).tocsr()

# ---------- cell machinery ----------
def cell_ops(g):
    """Axi, Aeta : (12,16) matrices mapping the local 4x4 coefficient block to the
    Bernstein coefficients of dU/dxi (3x4) and dU/deta (4x3) on a cell."""
    Axi=np.zeros((12,16)); Aeta=np.zeros((12,16))
    for a in range(4):
        for b in range(4):
            e=np.zeros((4,4)); e[a,b]=1.
            d=(e[1:,:]-e[:-1,:])/g.hx          # 3x4
            Axi[:,a*4+b]=(M2@d@M3.T).ravel()
            f=(e[:,1:]-e[:,:-1])/g.hy          # 4x3
            Aeta[:,a*4+b]=(M3@f@M2.T).ravel()
    return Axi,Aeta

def cell_tables(g):
    """per-cell constants: coefficient indices (ncell,16), rate bounds, y' bounds"""
    k,l=np.meshgrid(np.arange(g.nx),np.arange(g.ny),indexing='ij')
    k=k.ravel(); l=l.ravel(); nc=len(k)
    I=np.zeros((nc,16),dtype=np.int64)
    for a in range(4):
        for b in range(4): I[:,a*4+b]=g.idx(k+a,l+b)
    xlo=g.xn[k]; xhi=g.xn[k+1]; ylo=g.yn[l]; yhi=g.yn[l+1]
    Llo=rates(xlo,ylo); Lhi=rates(xhi,yhi)
    dlo=g.dy(g.eta[l]); dhi=g.dy(g.eta[l+1])
    return dict(k=k,l=l,I=I,xlo=xlo,xhi=xhi,ylo=ylo,yhi=yhi,Llo=Llo,Lhi=Lhi,dlo=dlo,dhi=dhi)

def cell_H(g,T,Axi,Aeta,c,grad=False,clip=None):
    """rigorous upper bound of H(z,grad U) on every cell, and (optionally) subgradients."""
    C=c[T['I']]                       # (nc,16)
    Bx=C@Axi.T/g.Lx                   # (nc,12)  values of dU/dx
    Be=C@Aeta.T                       # (nc,12)  values of dU/deta
    ix_hi=Bx.argmax(1); ix_lo=Bx.argmin(1)
    px_hi=Bx[np.arange(len(C)),ix_hi]; px_lo=Bx[np.arange(len(C)),ix_lo]
    ie_hi=Be.argmax(1); ie_lo=Be.argmin(1)
    ue_hi=Be[np.arange(len(C)),ie_hi]; ue_lo=Be[np.arange(len(C)),ie_lo]
    a=T['dlo']; b=T['dhi']                       # 0 < a <= y'(eta) <= b
    py_hi=np.where(ue_hi>0, ue_hi/a, ue_hi/b)
    py_lo=np.where(ue_lo<0, ue_lo/a, ue_lo/b)
    sx_hi=np.where(ue_hi>0,1/a,1/b); sx_lo=np.where(ue_lo<0,1/a,1/b)   # d py / d ue
    m=np.zeros((len(C),8))
    for q in range(8):
        m[:,q]=(px_hi if NUX[q]>0 else px_lo)*NUX[q]+(py_hi if NUY[q]>0 else py_lo)*NUY[q]
    if clip is not None: m=np.minimum(m,clip)
    E=np.exp(m)-1.0
    L=np.where(E>0,T['Lhi'],T['Llo'])
    Hc=(L*E).sum(1)
    if not grad: return Hc,None
    W=L*(E+1.0)                                   # (nc,8)  dH/dm_q
    wx_hi=(W*(NUX>0)*NUX).sum(1); wx_lo=(W*(NUX<0)*NUX).sum(1)
    we_hi=(W*(NUY>0)*NUY).sum(1)*sx_hi; we_lo=(W*(NUY<0)*NUY).sum(1)*sx_lo
    G=(wx_hi[:,None]*Axi[ix_hi]/g.Lx + wx_lo[:,None]*Axi[ix_lo]/g.Lx
       + we_hi[:,None]*Aeta[ie_hi] + we_lo[:,None]*Aeta[ie_lo])     # (nc,16)
    return Hc,G

def val_op():
    A=np.zeros((16,16))
    for a in range(4):
        for b in range(4):
            e=np.zeros((4,4)); e[a,b]=1.
            A[:,a*4+b]=(M3@e@M3.T).ravel()
    return A

def reduction(g):
    """c = S @ w, where w = [free coefficients ..., c0]; collar (top/right) tied to c0."""
    i,j=np.meshgrid(np.arange(g.mx),np.arange(g.my),indexing='ij')
    i=i.ravel(); j=j.ravel()
    collar=(i>=g.mx-4)|(j>=g.my-4)
    free=np.where(~collar)[0]; nf=len(free)
    rows=np.concatenate([free,np.where(collar)[0]])
    cols=np.concatenate([np.arange(nf),np.full(collar.sum(),nf)])
    S=sp.coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(g.N,nf+1)).tocsr()
    return S,nf

def bspl2_vals(u):
    u=np.asarray(u,float)
    return np.stack([(1-u)**2, 1+2*u-2*u*u, u*u],-1)/2.

def grad_mats(g,X,Y):
    """sparse Gx,Gy with  dU/dx = Gx@c ,  dU/dy = Gy@c  at the points (X,Y)."""
    X=np.asarray(X,float); Y=np.asarray(Y,float)
    xi=g.xi_of(X); eta=g.eta_of(Y)
    kx=np.clip((xi/g.hx).astype(int),0,g.nx-1); ky=np.clip((eta/g.hy).astype(int),0,g.ny-1)
    ux=xi/g.hx-kx; uy=eta/g.hy-ky
    Bx=bspl_vals(ux); By=bspl_vals(uy); Qx=bspl2_vals(ux); Qy=bspl2_vals(uy)
    n=len(X); yp=g.dy(eta)
    R=[];C=[];Vx=[];Vy=[]
    for a in range(4):
        for b in range(4):
            col=g.idx(kx+a,ky+b); R.append(np.arange(n)); C.append(col)
            vx=np.zeros(n); vy=np.zeros(n)
            if a>0: vx+=Qx[:,a-1]*By[:,b]
            if a<3: vx-=Qx[:,a]*By[:,b]
            if b>0: vy+=Bx[:,a]*Qy[:,b-1]
            if b<3: vy-=Bx[:,a]*Qy[:,b]
            Vx.append(vx/(g.hx*g.Lx)); Vy.append(vy/(g.hy*yp))
    R=np.concatenate(R); C=np.concatenate(C)
    Gx=sp.coo_matrix((np.concatenate(Vx),(R,C)),shape=(n,g.N)).tocsr()
    Gy=sp.coo_matrix((np.concatenate(Vy),(R,C)),shape=(n,g.N)).tocsr()
    return Gx,Gy
