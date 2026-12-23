"""Sharper matched-Gaussian residual using temporal increments and axial BV.
All-space matched Gaussian model, not the actual exterior-wall model."""
import json
from pathlib import Path
import numpy as np
from mpmath import iv as I
import study as s
D=Path(__file__).resolve().parent.parent/'data'; I.dps=40
M=lambda x:I.mpf(float(x));up=lambda x:float(np.nextafter(float(x.b),np.inf));dn=lambda x:float(np.nextafter(float(x.a),-np.inf))

def main():
 nt=120;nx=8;N=4;L=2000.;dz=L/nx;dt=30*s.YEAR/nt;alpha=1.125e-6;k=2.7;sig=.0834;m=14.;c=m/4*s.CP;d=16.94122314453125;r=s.hydraulics(2000,m,'combined')[0];b=dz/c;ra=b/-np.expm1(-b/r)
 G=lambda t:I.log(1+M(alpha)*t/(M(sig)**2))/(4*I.pi*M(k))
 gg=[G(M(dt)*j) for j in range(nt+1)];g=np.array([(dn(x)+up(x))/2 for x in gg]);dg=np.diff(g);q=np.zeros((nt,nx))
 for n in range(nt):
  for j in range(nx):q[n,j]=(1-b*sum(q[n,:j])-np.dot(dg[1:n+1][::-1],q[:n,j]))/(ra+dg[0])
 assert q.min()>0;drop=q[:-1]-q[1:];assert drop.min()>0 and np.all(q[:-1]<=2*q[1:]);assert np.max(abs(q-np.load(D/'r5_gaussian_trial.npy')))<1e-12; q=np.load(D/'r5_gaussian_trial.npy')
 # Certified endpoint residual (same q exact, self-line kernel). Axial
 # resistance interpolation replaced below by exact piecewise linear Jq/c.
 B=M(dz)/M(c);RR=B/(1-I.exp(-B/M(r))); E=0.
 for n in range(nt):
  for j in range(nx):
   z=1-RR*M(q[n,j])-B*sum(M(x) for x in q[n,:j])-sum((gg[n-i+1]-gg[n-i])*M(q[i,j]) for i in range(n+1));E=max(E,up(abs(z)))
 # Temporal increment at end of each interval vs its interior. For t at
 # fraction f into cell n, D=q0*(G((n+1)dt)-G((n+f)dt)) minus load-drop
 # increments. Bound increments directly, no cancellation of two large H.
 S=64; sqsum=I.mpf(0);maxr=0.
 # Shared interval arrays for all age increments, then outward binary64
 # evaluation of nonnegative sums (<=120 terms; explicit cushion).
 vals=[]
 for j in range(S+1):
  vals.append([(dn(gg[a+1]-G(M(dt)*(a+I.mpf(j)/S))),up(gg[a+1]-G(M(dt)*(a+I.mpf(j)/S)))) for a in range(nt)])
 a=np.array(vals);a[:,:,0]=np.maximum(0,a[:,:,0]);a[:,:,1]=np.maximum(0,a[:,:,1]);acc=0.
 # Local axial term over every point z: (ra-r-b*theta) q. Use integral
 # in theta of squared sum, or conservative triangle RMS; use exact
 # analytic RMS for affine local term and Minkowski with temporal term.
 for n in range(nt):
  for j in range(S):
   l=q[0]*a[j+1,n,0];u=q[0]*a[j,n,1]
   if n:
    l=l-np.einsum('i,ij->j',a[j,:n,1],drop[n-1::-1]);u=u-np.einsum('i,ij->j',a[j+1,:n,0],drop[n-1::-1])
   # All abs terms <100, 500 operations -> <1e-10 absolute error.
   w=np.maximum(abs(l),abs(u))+1e-10;acc+=np.sum(w*w);maxr=max(maxr,float(w.max()))
 time_rms=up(I.sqrt(M(acc)*(1+M(1e-10))/(nt*S*nx)))
 qrms=up(I.sqrt(M(float(np.sum(q*q)))*(1+M(1e-12))/(nt*nx)));axial=up(I.sqrt((RR-M(r)-B/2)**2+B**2/12)*M(qrms))
 # For a zero-extended piecewise-constant axial profile f, translation
 # differences are exact for |h|<=dz and bounded by ||f||inf TV(f)|h|
 # otherwise. Jensen and Gaussian first absolute moments give L2 bound.
 jumps=np.diff(np.c_[np.zeros(nt),q,np.zeros(nt)],axis=1);J=float(np.nextafter(np.mean(np.sum(jumps*jumps,axis=1))*(1+1e-12),np.inf));qm=float(np.sqrt(np.mean(np.max(q,axis=1)**2))*(1+1e-12));TV=2*qm # monotone along z
 assert np.all(np.diff(q,axis=1)<0)
 T=nt*dt;ages=np.r_[0.,T*2.**np.arange(-48,1)]
 space=I.mpf(0)
 for l,u in zip(ages[:-1],ages[1:]):
  U=M(u);z=2*I.sqrt(M(alpha)*U/I.pi)*(M(J)+M(qm)*M(TV)*I.exp(-M(dz)**2/(4*M(alpha)*U)))/M(L);space+=(G(U)-G(M(l)))*I.sqrt(z)
 # Cross-lateral normalized RMS <= qmax times each radial integral;
 # E1(x) <= exp(-x)/x and at most 2 nearest, one 200m (safe all rows).
 def cross(dist):
  x=M(dist)**2/(4*(M(sig)**2+M(alpha)*M(T)));return I.exp(-x)/(x*4*I.pi*M(k))
 crossbound=up(M(qm)*(2*cross(100)+cross(200)));sp=up(space);rms=up(M(E)+M(time_rms)+M(axial)+M(sp)+M(crossbound));err=up(M(N)*I.sqrt(M(L)*M(c)/(2*M(r)))*M(rms)*M(d));Q=up(M(float(q.mean()))*M(N)*M(L)*M(d)*(1+M(1e-12)))
 result=dict(model='matched Gaussian unbounded homogeneous rock, 4x2000m',nt=nt,nx=nx,temporal_subcells=S,endpoint_residual_upper=E,time_rms_upper=time_rms,axial_rms_upper=axial,finite_axial_gaussian_rms_upper=sp,cross_lateral_rms_upper=crossbound,total_normalized_rms_upper=rms,total_K_upper=up(M(rms)*M(d)),trial_heat_W=Q,mean_heat_error_W=err,mean_heat_lower_W=max(0,Q-err-1e-5),mean_heat_upper_W=Q+err+1e-5)
 (D/'r6_thermal_rms.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
if __name__=='__main__':main()
