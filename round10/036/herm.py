#!/usr/bin/env python3
"""C1 tensor-Hermite strong least-squares reference for a 2D open dielectric ring.
All residual integrals of the rounded candidate are computed using integer
polynomial coefficients and exact monomial Gram matrices. Local SciPy proposes
coefficients only. This is a lossy linear scalar TMz benchmark, NOT a 3D Kerr chip.
"""
from fractions import Fraction as Q
from pathlib import Path
import math,json,argparse,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import os,signal
def nd_order(m1,leaf=8):
 # nested-dissection order of the nodes of the m1 x m1 node grid (node = jy*m1+ix); 2D fill O(N log N)
 out=[]
 def rec(x0,x1,y0,y1):
  w=x1-x0;hg=y1-y0
  if w<=0 or hg<=0:return
  if w*hg<=leaf*leaf:
   jy,ix=np.meshgrid(np.arange(y0,y1),np.arange(x0,x1),indexing='ij');out.append((jy*m1+ix).ravel());return
  if w>=hg:
   c=(x0+x1)//2;rec(x0,c,y0,y1);rec(c+1,x1,y0,y1);out.append(np.arange(y0,y1)*m1+c)
  else:
   c=(y0+y1)//2;rec(x0,x1,y0,c);rec(x0,x1,c+1,y1);out.append(c*m1+np.arange(x0,x1))
 rec(0,m1,0,m1);o=np.concatenate(out);assert len(o)==m1*m1 and len(np.unique(o))==m1*m1;return o
def nd_solve(A,rhs,m1):
 # Hermitian positive definite normal equations: LU in nested-dissection order, no pivoting (memory ~1/2+ of COLAMD)
 from scipy.sparse.linalg import splu
 o=nd_order(m1);p=(4*o[:,None]+np.arange(4)[None,:]).ravel();Ap=A[p][:,p].tocsc()
 lu=splu(Ap,permc_spec='NATURAL',diag_pivot_thresh=0.0,options=dict(SymmetricMode=True))
 zp=lu.solve(rhs[p]);z=np.empty_like(zp);z[p]=zp;return z
signal.signal(signal.SIGALRM,lambda *a:(_ for _ in ()).throw(SystemExit('DEADLINE')));signal.alarm(int(os.environ.get('DEADLINE_S','870')))
ROOT=Path(os.environ.get('HROOT','.'));S=10**12;k=4;beta=50;sig=16;bw=200
# 1D Hermite coefficients, endpoint values and reference-coordinate derivatives.
H=np.array([[1,0,0,0],[0,1,0,0],[-3,-2,3,-1],[2,1,-2,1]],dtype=np.int64)
P=np.kron(H,H) # monomial order x-degree then y-degree; dof order x index then y index
D1=np.zeros((4,4),dtype=np.int64);D2=D1.copy()
for i in range(1,4):D1[i-1,i]=i
for i in range(2,4):D2[i-2,i]=i*(i-1)
Lap=np.kron(D2,np.eye(4,dtype=np.int64))+np.kron(np.eye(4,dtype=np.int64),D2)
M4=np.array([[420//(i+j+1) for j in range(4)] for i in range(4)],dtype=np.int64);M2=np.kron(M4,M4)
M5=np.array([[2520//(i+j+1) for j in range(5)] for i in range(5)],dtype=np.int64)
# boundary evaluation and outward derivative reference coefficients for x-/x+/y-/y+.
E=[];N=[]
for dim in [0,1]:
 for side in [0,1]:
  ev=np.array([1,0,0,0] if side==0 else [1,1,1,1],dtype=np.int64)
  dn=((-1 if side==0 else 1)*ev@D1)
  E.append(np.kron(ev.reshape(1,4),np.eye(4,dtype=np.int64)) if dim==0 else np.kron(np.eye(4,dtype=np.int64),ev.reshape(1,4)))
  N.append(np.kron(dn.reshape(1,4),np.eye(4,dtype=np.int64)) if dim==0 else np.kron(np.eye(4,dtype=np.int64),dn.reshape(1,4)))
E=[np.vstack([v,np.zeros((1,16),dtype=np.int64)]) for v in E];N=[np.vstack([v,np.zeros((1,16),dtype=np.int64)]) for v in N]

def pnum(j,n):
 # p=16 t^2(1-t)^2 on port t=(2j-3n+2xi)/n.
 j=int(j);n=int(n);a=2*j-3*n;v=np.array([a,2],dtype=object);z=np.array([n-a,-2],dtype=object)
 return 16*np.convolve(np.convolve(v,v),np.convolve(z,z))

def intnorm(pr,pi,G):
 # exact integrated squared norm of real+imag polynomials (Gram numerator only).
 return int(np.sum((pr@G)*pr)+np.sum((pi@G)*pi))
def sqrtup(q,scale=10**12):
 n=math.isqrt(q.numerator*scale*scale//q.denominator)
 return Q(n+(Q(n*n,scale*scale)<q),scale)

def run(n,replay=False):
 assert n%8==0;m=8*n;nd=4*(m+1)**2
 j,i=np.meshgrid(np.arange(m),np.arange(m),indexing='ij');ii=i.ravel();jj=j.ravel();ne=len(ii)
 ids=[]
 for a in range(4):
  for b in range(4):
   ndx=((jj+b//2)*(m+1)+ii+a//2)
   ids.append(4*ndx+2*(a%2)+(b%2))
 ids=np.stack(ids,axis=1)
 xx=2*(ii//(n//8))-63;yy=2*(jj//(n//8))-63;rad=xx*xx+yy*yy
 er=np.where(((20**2<=rad)&(rad<=28**2))|((yy>=-40)&(yy<=-32)),4,1)
 # Least squares matrix with volume and boundary residual weights matching the proof.
 volmat={}
 for e in [1,4]:
  C=(n*n*Lap+k*k*(e+.1j)*np.eye(16))@P
  volmat[e]=C.conj().T@(M2/420**2)@C/(n*n*sig)
 K=np.empty((ne,16,16),complex);K[er==1]=volmat[1];K[er==4]=volmat[4]
 rhs=np.zeros(nd,complex);edge_info=[]
 for side,sel in enumerate([ii==0,ii==m-1,jj==0,jj==m-1]):
  sel=np.flatnonzero(sel);B=(n*N[side]-1j*k*E[side])@P
  K[sel]+=B.conj().T@(M5/2520)@B/(n*bw)
  inp=(side==0)&(jj[sel]>=3*n//2)&(jj[sel]<2*n)
  out=(side==1)&(jj[sel]>=3*n//2)&(jj[sel]<2*n)
  gg=np.zeros((len(sel),5),complex)
  for t in np.flatnonzero(inp):gg[t]=-2j*k*np.asarray(pnum(jj[sel[t]],n),dtype=float)/n**4
  lr=gg@(M5/2520)@B.conj()/(n*bw)
  np.add.at(rhs,ids[sel].ravel(),lr.ravel())
  edge_info.append((side,sel,inp,out))
 A=coo_matrix((K.ravel(),(np.repeat(ids,16,axis=1).ravel(),np.tile(ids,(1,16)).ravel())),shape=(nd,nd)).tocsc();del K
 wp=ROOT/'data'/f'r11_hermite_n{n}_field.npz'
 if replay:
  wit=np.load(wp,allow_pickle=False);assert int(wit['scale'])==S and int(wit['n'])==n
  zr=wit['real'];zi=wit['imag'];assert zr.shape==zi.shape==(nd,)
  z=zr.astype(float)/S+1j*zi.astype(float)/S
 else:
  z=nd_solve(A,rhs,m+1) if os.environ.get('SOLVER','nd')=='nd' else spsolve(A,rhs);assert np.all(np.isfinite(z));zr=np.rint(z.real*S).astype(np.int64);zi=np.rint(z.imag*S).astype(np.int64)
  np.savez_compressed(wp,real=zr,imag=zi,scale=S,n=n)
 # exact field polynomial coefficients / S
 ur=zr.astype(object)[ids]@P.T.astype(object);ui=zi.astype(object)[ids]@P.T.astype(object)
 # PDE residual polynomials / (10 S)
 rr=10*n*n*(ur@Lap.T.astype(object))+k*k*(10*er[:,None].astype(object)*ur-ui)
 ri=10*n*n*(ui@Lap.T.astype(object))+k*k*(10*er[:,None].astype(object)*ui+ur)
 V=Q(intnorm(rr,ri,M2.astype(object)),100*S*S*420**2*n*n)
 Bsq=Q(0);outpower=Q(0)
 for side,sel,inp,out in edge_info:
  re=ur[sel]@E[side].T.astype(object);im=ui[sel]@E[side].T.astype(object)
  rr=(n*(ur[sel]@N[side].T.astype(object))+k*im)*n**4
  ri=(n*(ui[sel]@N[side].T.astype(object))-k*re)*n**4
  for t in np.flatnonzero(inp):ri[t]+=2*k*S*pnum(jj[sel[t]],n)
  Bsq+=Q(intnorm(rr,ri,M5.astype(object)),S*S*n**8*2520*n)
  if np.any(out):outpower+=Q(intnorm(re[out],im[out],M5.astype(object)),S*S*2520*n)
 # Exact incident normalized power: 1/2*16^2*Beta(5,5).
 pin=Q(128,630)
 # stage-10 bound: imaginary-part (absorption) estimate, valid when R1=0
 # 1.6||e||^2+4||e||_dO^2 <= a||e||+b||e||_dO  =>  ||e||_dO <= (b+sqrt(b^2+2.5a^2))/8
 a_up=sqrtup(V);b_up=sqrtup(Bsq);inner=b_up*b_up+Q(5,2)*a_up*a_up
 y_up=(b_up+sqrtup(inner))/8
 outlo=Q(math.isqrt(outpower.numerator*10**24//outpower.denominator),10**12)
 low2=max(Q(0),outlo-y_up)**2/pin;high2=min(Q(1),(sqrtup(outpower)+y_up)**2/pin)
 error2=(1+beta*beta)*(V/sig+Bsq/bw);terr=sqrtup(error2/bw)
 outlo=Q(math.isqrt(outpower.numerator*10**24//outpower.denominator),10**12)
 low=max(Q(0),outlo-terr)**2/pin;high=min(Q(1),(sqrtup(outpower)+terr)**2/pin)
 q=dict(n=n,dof=nd,h=1/n,incident_power=str(pin),candidate_transmission=float(outpower/pin),
  volume_residual_sq=str(V),boundary_residual_sq=str(Bsq),trace_error_upper=str(terr),
  certified_transmission_lower=str(low),certified_transmission_upper=str(high),
  numerical_normal_equation_residual=float(np.max(abs(A@z-rhs))),
  outpower=str(outpower),trace_error_upper_imag=str(y_up),
  certified_transmission_lower_imag=str(low2),certified_transmission_upper_imag=str(high2),
  lower_imag_float=float(low2),upper_imag_float=float(high2),trace_imag_float=float(y_up))
 print('R11_HERMITE',json.dumps({**q,'trace_error_float':float(terr),'lower_float':float(low),'upper_float':float(high)}),flush=True);return q
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',nargs='+',type=int,default=[8,16,24]);p.add_argument('--replay',action='store_true');args=p.parse_args();q=[run(n,args.replay) for n in args.n]
 if not args.replay:(ROOT/'data'/('cert_'+'_'.join(map(str,args.n))+'.json')).write_text(json.dumps(q,indent=2))
 else:
  saved={a['n']:a for a in json.loads((ROOT/'data'/'r11_open_tm_hermite.json').read_text())}
  for a in q:
   for key in ['volume_residual_sq','boundary_residual_sq','trace_error_upper','certified_transmission_lower','certified_transmission_upper']:
    assert a[key]==saved[a['n']][key],(a['n'],key)
  print('PASS exact stored Hermite residual replay')
