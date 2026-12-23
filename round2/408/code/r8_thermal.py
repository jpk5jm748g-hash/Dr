"""Joint signed temporal/local axial residual and refined positive goal quadrature."""
import json,numpy as np
from mpmath import iv as I
from r6_goal import kernel,iv,lo,hi,add,sub,mul,div,mean,isum,D,s
I.dps=40;M=lambda x:I.mpf(float(x));up=lambda a:float(hi(float(a.b)));dn=lambda a:float(lo(float(a.a)))
def main():
 q=np.load(D/'r5_gaussian_trial.npy');nt,nx=q.shape;N=4;L=2000.;dz=L/nx;dt=30*s.YEAR/nt;alpha=1.125e-6;k=2.7;sig=.0834;drive=16.94122314453125;m=14.;c=m/4*s.CP;r=s.hydraulics(2000,m,'combined')[0];B=M(dz)/M(c);RR=B/(1-I.exp(-B/M(r)));G=lambda t:I.log(1+M(alpha)*t/(M(sig)**2))/(4*I.pi*M(k));gg=[G(M(dt)*j) for j in range(nt+1)];drop=q[:-1]-q[1:];assert drop.min()>0
 S=256;a=np.array([[(dn(gg[n+1]-G(M(dt)*(n+I.mpf(j)/S))),up(gg[n+1]-G(M(dt)*(n+I.mpf(j)/S)))) for n in range(nt)] for j in range(S+1)]);a=np.maximum(a,0.)
 old=json.loads((D/'r6_thermal_rms.json').read_text());err=old['endpoint_residual_upper'];coef=(dn(RR-M(r)-B/2),up(RR-M(r)-B/2));bup=up(B)
 qmean=mul(iv(q),coef);acc=0.
 for n in range(nt):
  l=q[0][None,:]*a[1:,n,0,None];u=q[0][None,:]*a[:-1,n,1,None]
  if n:
   l-=a[:-1,:n,1]@drop[n-1::-1];u-=a[1:,:n,0]@drop[n-1::-1]
  # signed temporal and local affine residual; variance exactly B^2 q^2/12.
  # 1e-9 absolute padding dominates <=120 positive products/sums and subtraction.
  l=l+qmean[0][n]-err-1e-9;u=u+qmean[1][n]+err+1e-9
  w=np.maximum(abs(l),abs(u));acc+=np.sum(w*w+(bup*q[n])**2/12)
 joint=up(I.sqrt(M(acc)*(1+M(1e-10))/(nt*S*nx)))
 prev=json.loads((D/'r7_thermal.json').read_text());R=up(M(joint)+M(prev['spatial_rms_upper'])+M(old['cross_lateral_rms_upper']))
 kl,ku=kernel(nt,nx,dt,dz,alpha,k,sig,1024);np.savez(D/'r8_goal_kernel.npz',lower=kl,upper=ku)
 qs=q[::-1,::-1].copy();w=np.zeros_like(kl);axis=np.abs(np.arange(nx)[:,None]-np.arange(nx)[None,:]);counts=np.array([4,6,4,2])
 for lag in range(nt):
  mat=qs[lag:].T@q[:nt-lag];aa=np.bincount(axis.ravel(),weights=mat.ravel(),minlength=nx);w[lag]=aa[:,None]*counts[None,:]/(N*nx*nt)
 wi=(np.maximum(0,lo(w*(1-1e-10))),hi(w*(1+1e-10)));K=isum(mul(wi,(kl,ku)));prefix=np.cumsum(q,axis=1)-q;prefix=(np.maximum(0,lo(prefix-1e-12)),hi(prefix+1e-12));jt=mul(div(iv(dz),iv(c)),add(prefix,mul(iv(.5),iv(q))));local=mean(mul(iv(qs),add(mul(iv(r),iv(q)),jt)));avg=mean(iv(q));corr=sub(sub(avg,local),K);goal=mul(iv(N*L*drive),add(avg,corr));rem=up(M(N*L)*M(drive)*M(R)**2/M(r));low=max(prev['mean_heat_lower_W'],dn(M(float(goal[0]))-M(rem)));high=min(prev['mean_heat_upper_W'],up(M(float(goal[1]))+M(rem)));assert low<=high
 obj=dict(temporal_subcells=S,goal_subcells=1024,joint_signed_rms_upper=joint,prior_separate_rms_sum=old['endpoint_residual_upper']+old['time_rms_upper']+old['axial_rms_upper'],normalized_total_rms_upper=R,physical_total_rms_upper_K=up(M(R)*M(drive)),corrected_goal_W=list(map(float,goal)),quadratic_remainder_W=rem,mean_heat_lower_W=low,mean_heat_upper_W=high,scope='same matched Gaussian continuum trial as R7');(D/'r8_thermal.json').write_text(json.dumps(obj,indent=2));print(obj,flush=True)
if __name__=='__main__':main()
