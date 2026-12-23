"""Goal-oriented residual evaluation on the exact R5 matched Gaussian model.
Time/axial reversal and positive kernel quadrature; no physical wall claim."""
import json, math
import numpy as np
from pathlib import Path
import study as s
from r5_phase import iv,lo,hi,add,sub,mul,div,exp,log
from continuous import isum,mean
from mpmath import iv as I
D=Path(__file__).resolve().parent.parent/'data'; I.dps=40
M=lambda x:I.mpf(float(x));

def sqrt(a):return np.maximum(0,lo(np.sqrt(np.maximum(0,a[0])))),hi(np.sqrt(np.maximum(0,a[1])))
def bounds(a):return float(lo(float(a.a))),float(hi(float(a.b)))
def kernel(nt,nx,dt,dz,alpha,k,sig,S):
 # exact dyadic subdivisions of exactly representable time step; special near-zero bins
 edges=np.r_[0.,dt/S*2.**np.arange(-36,0),np.arange(1,nt*S+1)*dt/S];a,b=edges[:-1],edges[1:];j=np.minimum(nt-1,np.floor(a/dt).astype(int));assert np.all(b<=(j+1)*dt)
 A=add(mul(iv(alpha),iv(a)),mul(iv(sig),iv(sig)));B=add(mul(iv(alpha),iv(b)),mul(iv(sig),iv(sig)))
 pi=bounds(I.pi); G=div(log(div(B,A)),mul(iv(4*k),pi));G=(np.maximum(0,G[0]),G[1]); assert G[1].min()>0
 # E[Z_+] = sqrt(alpha*t/pi); E[(Z-l)_+] <= E[Z 1_{Z>l}]
 m=sqrt(div(mul(iv(alpha),(a,b)),pi));z=div(iv(dz*dz),mul(iv(4*alpha),iv(np.maximum(b,1e-300))));tail=mul(iv(m[1]),exp((-z[1],-z[0])))[1];p0=(np.maximum(0,sub(iv(1.),div(iv(2*m[1]),iv(dz)))[0]),np.minimum(1.,add(sub(iv(1.),div(iv(2*m[0]),iv(dz))),div(iv(2*tail),iv(dz)))[1]));p1=(np.maximum(0,div(sub(iv(m[0]),iv(2*tail)),iv(dz))[0]),div(iv(m[1]),iv(dz))[1]);p2=(np.zeros_like(a),div(iv(tail),iv(dz))[1]);
 # radial factor monotonic age, self exactly one. axially matched Gaussian is radial only.
 rows=[]
 for d in (0,100,200,300):
  radial=exp(neg(div(iv(d*d),mul(iv(4.),(A[0],B[1]))))) if d else iv(np.ones_like(a));rows.append(mul(G,radial))
 # hat time weights at adjacent integer lags, no shared endpoint overlap of positive measure
 f=div(sub((a,b),iv(j*dt)),iv(dt));f=(np.maximum(0,f[0]),np.minimum(1.,f[1]));w0=sub(iv(1.),f);w0=(np.maximum(0,w0[0]),np.minimum(1,w0[1]));
 loarr=np.zeros((nt,nx,4));hiarr=np.zeros_like(loarr)
 for ax in range(nx):
  pp=p0 if ax==0 else p1 if ax==1 else p2
  for h,rad in enumerate(rows):
   g=mul(rad,pp)
   for off,w in [(0,w0),(1,f)]:
    q=mul(g,w);valid=j+off<nt;l=np.bincount((j+off)[valid],weights=np.maximum(0,q[0][valid]),minlength=nt);u=np.bincount((j+off)[valid],weights=q[1][valid],minlength=nt);loarr[:,ax,h]+=l;hiarr[:,ax,h]+=u
 # at most 2*S+36+2 normal additions; positive. 1e-10 exceeds gamma.
 return np.maximum(0,lo(loarr*(1-1e-10))),hi(hiarr*(1+1e-10))
def neg(a):return -a[1],-a[0]
def main():
 q=np.load(D/'r5_gaussian_trial.npy');nt,nx=q.shape;N=4;L=2000.;dz=L/nx;dt=30*s.YEAR/nt;alpha=1.125e-6;k=2.7;sig=.0834;m=14.;c=m/4*s.CP;drive=16.94122314453125;r=s.hydraulics(2000,m,'combined')[0];qstar=q[::-1,::-1].copy();R=json.loads((D/'r6_thermal_rms.json').read_text())['total_normalized_rms_upper'];
 kl,ku=kernel(nt,nx,dt,dz,alpha,k,sig,128);np.savez(D/'r6_goal_kernel.npz',lower=kl,upper=ku)
 # Accumulate nonnegative weights <qstar,Kq> in normalized space-time inner product.
 w=np.zeros_like(kl);axis=np.abs(np.arange(nx)[:,None]-np.arange(nx)[None,:]);counts=np.array([4,6,4,2]);
 for lag in range(nt):
  mat=qstar[lag:].T @ q[:nt-lag];aa=np.bincount(axis.ravel(),weights=mat.ravel(),minlength=nx);w[lag]=aa[:,None]*counts[None,:]/(N*nx*nt)
 wi=(np.maximum(0,lo(w*(1-1e-10))),hi(w*(1+1e-10)));K=isum(mul(wi,(kl,ku)))
 # Local terms integrated exactly for constant trial, axial J uses midpoint of cell.
 prefix=np.cumsum(q,axis=1)-q;prefix=(np.maximum(0,lo(prefix-1e-12)),hi(prefix+1e-12));jterm=mul(div(iv(dz),iv(c)),add(prefix,mul(iv(.5),iv(q))));local=mean(mul(iv(qstar),add(mul(iv(r),iv(q)),jterm)));avg=mean(iv(q));corr=sub(sub(avg,local),K);goal=mul(iv(N*L*drive),add(avg,corr));
 # <e*,R> <= ||R||_rms^2/r because U is an isometry.
 remainder=div(mul(iv(N*L*drive),mul(iv(R),iv(R))),iv(r))[1];bound=[float(lo(goal[0]-remainder)),float(hi(goal[1]+remainder))];old=json.loads((D/'r6_thermal_rms.json').read_text());bound=[max(bound[0],old['mean_heat_lower_W']),min(bound[1],old['mean_heat_upper_W'])]
 out=dict(quad_subcells_per_step=128,normal_residual_rms_upper=R,adjoint_pairing_interval=[float(corr[0]),float(corr[1])],corrected_goal_W=[float(goal[0]),float(goal[1])],quadratic_remainder_W=float(remainder),mean_heat_lower_W=bound[0],mean_heat_upper_W=bound[1],scope='matched Gaussian, R5 exact frozen geometry only; scalar goal enclosure')
 (D/'r6_goal.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
