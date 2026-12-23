"""Localized finite-line Gaussian residual via exact step jumps and time RMS.
Retain R6 pairing; improve only its rigorously bounded remainder."""
import json
import numpy as np
from mpmath import iv as I
from r4_continuum import erf_bounds
from continuous import iv,lo,hi,add,mul,div,sub,mean,isum
from pathlib import Path
import study as s
D=Path(__file__).resolve().parent.parent/'data';I.dps=40
M=lambda x:I.mpf(float(x));up=lambda a:float(hi(float(a.b)));down=lambda a:float(lo(float(a.a)))

def main():
 q=np.load(D/'r5_gaussian_trial.npy');nt,nx=q.shape;L=2000.;N=4;dz=L/nx;alpha=1.125e-6;k=2.7;sig=.0834;T=30*s.YEAR;drive=16.94122314453125;r=s.hydraulics(2000,14.,'combined')[0]
 # Exact zero-extended step jumps at each axial grid interface. Norms are
 # RMS in the complete time interval, so causal time shifts only reduce them.
 q0=iv(np.c_[np.zeros(nt),q,np.zeros(nt)]);jumps=sub((q0[0][:,1:],q0[1][:,1:]),(q0[0][:,:-1],q0[1][:,:-1]));j=np.maximum(abs(jumps[0]),abs(jumps[1]));J=hi(np.sqrt(mean(mul(iv(j),iv(j)),axis=0)[1]));
 # dyadic age bins, split each octave into 32 pieces; all bins included.
 ages=np.r_[0.,T*2.**np.arange(-48,1)];S=32;edges=np.unique(np.concatenate([np.linspace(a,b,S+1) for a,b in zip(ages[:-1],ages[1:]) ]));assert edges[0]==0 and edges[-1]==T
 # Spatial intervals of width 0.25 m exactly representable.
 z=np.linspace(0,L,8001);a,b=z[:-1],z[1:];boundaries=np.arange(nx+1)*dz;dist=np.maximum(0.,np.maximum(lo(a[:,None]-boundaries),lo(boundaries-b[:,None])));dist=dist.astype(float)
 G=lambda t:I.log(1+M(alpha)*M(t)/(M(sig)**2))/(4*I.pi*M(k));w=[];den=[]
 for a0,b0 in zip(edges[:-1],edges[1:]):
  w.append(up(G(b0)-G(a0)));den.append(up(I.sqrt(4*M(alpha)*M(b0))))
 w=np.array(w);den=np.array(den);g=np.zeros_like(dist)
 for a0,b0 in zip(w,den):
  # erfc decreases in the nonnegative argument. R4's absolute error
  # enclosure includes the series and the Mills tail, not a point sample.
  x=np.maximum(0.,lo(dist/b0));# use inherited analytic bound, fast on active |x|<=3.5
  mask=x<=3.5;er=np.full_like(x,2e-6);er[mask]=np.minimum(1.,hi(1-erf_bounds(x[mask])[0]));g+=hi(.5*a0*er)
 # Nonnegative summations: <1600 terms, margins dominate gamma_n.
 g=hi(g*(1+1e-11));v=hi(np.sum(hi(g*J),axis=1)*(1+1e-12));space=float(hi(np.sqrt(mean(mul(iv(v),iv(v)))[1])))
 old=json.loads((D/'r6_thermal_rms.json').read_text());R=up(sum(M(old[a]) for a in ['endpoint_residual_upper','time_rms_upper','axial_rms_upper','cross_lateral_rms_upper'])+M(space));goal=json.loads((D/'r6_goal.json').read_text());rem=up(M(N*L)*M(drive)*M(R)**2/M(r));l=max(goal['mean_heat_lower_W'],down(M(goal['corrected_goal_W'][0])-M(rem)));u=min(goal['mean_heat_upper_W'],up(M(goal['corrected_goal_W'][1])+M(rem)));assert l<=u
 res=dict(age_bins=len(w),axial_subcells=len(z)-1,jump_rms_upper=J.tolist(),spatial_rms_upper=space,old_spatial_rms_upper=old['finite_axial_gaussian_rms_upper'],normalized_total_rms_upper=R,physical_total_rms_upper_K=up(M(R)*M(drive)),quadratic_remainder_W=rem,mean_heat_lower_W=l,mean_heat_upper_W=u,scope='R6 matched Gaussian model only; same trial and goal pairing');(D/'r7_thermal.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
if __name__=='__main__':main()
